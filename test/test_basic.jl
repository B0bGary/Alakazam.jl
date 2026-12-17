@testset "Basic Tensor Manipulation" begin
    #setup
    if 1 == 1
        flavour_indices = IndexSet("flavour", 2, EpsilonTensor, upper)
        spacetime_indices = IndexSet("spacetime", 4, upper)
        @indices a:f ∈ spacetime_indices
        @indices i:z ∈ flavour_indices
        x = Coordinate("x", spacetime_indices)
        θ = Coordinate("θ", flavour_indices)
    end
    ###############################################
    ### begin test cases
    ###############################################
    #consistent  zero() behaviour
    @test Alakazam. zero()==TensorExpression(0)
    @test !(Alakazam. zero()==TensorExpression(1))
    @test Alakazam. zero()==TensorExpression()
    @test Alakazam. zero()==0
    @test Alakazam. zero()==0.0
    # zero() is one shared object: nothing may change it, ≅ and canonicalise included
    let zero0 = Alakazam.zero(), Tz = Tensor("Tz", a=>lower), CP = Alakazam.CoeffPair
        @test isempty(summands(zero0)) && length(zero0) == 0
        @test Tz ≅ Tz
        @test canonicalise(Tz - Tz) == 0
        zero_raw = TensorExpression(Alakazam._RAW, CP[CP(0, TensorTerm(TensorSuperType[]))])
        @test canonicalise(zero_raw, true) == 0 && length(zero_raw) == 1
        @test Alakazam.zero() === zero0 && isempty(summands(zero0))
        # canonicalise(E, true) may reuse E, but builds its result apart from it
        Tz_twice = TensorExpression(Alakazam._RAW, CP[CP(1, TensorTerm(TensorSuperType[Tz])), CP(1, TensorTerm(TensorSuperType[Tz]))])
        @test canonicalise(Tz_twice, true) == 2Tz && length(Tz_twice) == 2
        # either form of zero prints as 0
        @test to_latex(Alakazam.zero()) == "0" && to_latex(TensorExpression()) == "0" && to_latex(copy(Tz - Tz)) == "0"
    end
    ##############
    #basic creation
    T1=Tensor("T")
    T2=Tensor("T", a=>lower)
    #should throw error since free indices don't match
    @test_throws FreeIndexMismatch() T1+T2
    ##############
    #fetching properties
    @test indices(T1)==[]
    @test indices(T2)==[a=>lower]

    #test metric popping
    texp1=pop_metric(T2)
    @test contract_metrics(texp1)==T2 #should contract properly


    #test kronecker elimination
    exp=KroneckerDelta([a=>upper, c=>lower])*Tensor("T", a=>lower)
    @test eliminate_kronecker(exp)==Tensor("T", c=>lower)

    #multiple kroneckers
    exp2=KroneckerDelta([a=>lower, b=>upper])KroneckerDelta([a=>upper, c=>lower])*Tensor("T", c=>upper)
    @test eliminate_kronecker(exp2)==Tensor("T", b=>upper)

    #a metric does not lower a delta's index: δ_{bc} would be read as mixed, and g_{ab}δ^a_c T^b come out
    #as T^c. Left to eliminate_kronecker, the delta renames the metric's index instead
    gd = Metric([a => lower, b => lower]) * KroneckerDelta([a => upper, c => lower]) * Tensor("T", b => upper)
    @test eliminate_kronecker(contract_metrics(gd)) == Tensor("T", c => lower)
    @test isZeroTens(simplify(eliminate_kronecker(contract_metrics(Metric([a => lower, b => lower]) * KroneckerDelta([a => upper, c => lower]))) -
                              Metric([b => lower, c => lower])))

    #default pos is upper, and su(2) indices so use epsilon as metric
    T1=Tensor("T", i=>lower, j=>lower)
    @test pop_metric(T1)==EpsilonTensor([i=>lower, k=>lower])*EpsilonTensor([j=>lower, l=>lower])*Tensor("T", [k=>upper, l=>upper])

    #contracting an epsilon needs to respect conventions for raising/lowering indices, so should give a minus sign
    tt=EpsilonTensor([i=>upper, k=>upper])*Tensor("T", i=>lower, j=>lower)
    @test eliminate_epsilon(tt)==-Tensor("T", k=>upper, j=>lower)

    @test (update_indices!(1);true)
    @test (rename_dummies(Tensor("T", [c=>lower,c=>upper]));true)

    @test (to_latex(tt);true)
    @test (to_latex((1+im/2)*tt);true)

    @test (fresh_indices(T1,tt);true)

    ###############################################
    ### equality distinguishes the kind of object, not just its name and indices.
    ### Boson, Fermion, Tensor and Mat differ in grading or in whether they commute, so equating
    ### them would let objects with different algebraic behaviour merge in a sum.
    ###############################################
    @test Tensor("W", [a => lower]) == Tensor("W", [a => lower])
    @test Tensor("W", [a => lower]) != Boson("W", [a => lower])
    @test Tensor("W", [a => lower]) != Fermion("W", [a => lower])
    @test Boson("W", [a => lower]) != Fermion("W", [a => lower])
    @test grading(Fermion("W", [a => lower])) != grading(Boson("W", [a => lower]))

    # hash agrees with ==, so the two never collide in a Dict or a merge
    @test hash(Tensor("W", [a => lower])) != hash(Fermion("W", [a => lower]))
    @test hash(Tensor("W", [a => lower])) == hash(Tensor("W", [a => lower]))

    # matrices are a distinct kind again: they need not commute
    @matrix EqMx
    @test EqMx("W") != Tensor("W")
    @test EqMx("W") == EqMx("W")

    # and the distinction survives into expressions, so unlike kinds do not cancel
    @test !isZeroTens(Tensor("W", [a => lower]) - Boson("W", [a => lower]))
    @test isZeroTens(Boson("W", [a => lower]) - Boson("W", [a => lower]))

    # the set holds the dimension its indices report, so it can be asked directly
    @test dimension(spacetime_indices) == spacetime_indices.range
    @test dimension(spacetime_indices) == dimension(a)
    @test dimension(IndexSet("dimcheck", 7, lower)) == 7
end