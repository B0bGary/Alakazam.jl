@testset "Threads" begin
    let xs = collect(1:1000)
        # map's results in order, and the first item's error, shared with the threads or not
        work = Alakazam._THREAD_WORK[]
        for w in (work, 0)
            Alakazam._THREAD_WORK[] = w
            try
                @test Alakazam._tmap(x -> x^2, xs) == xs .^ 2
                @test isempty(Alakazam._tmap(identity, Int[]))
                err = try Alakazam._tmap(x -> x in (300, 700) ? throw(DomainError(x)) : x, xs) catch e e end
                @test err isa DomainError && err.val == 300
            finally
                Alakazam._THREAD_WORK[] = work
            end
        end

        # every pass gives its sequential result: forced onto sums of four summands or more
        if Threads.nthreads() > 1
            st = IndexSet("th_st", (1, 3), upper, Metric)
            sp = IndexSet("th_sp", 2, upper, EpsilonTensor, fermionic)
            a, b, c, d = Index(["th_a", "th_b", "th_c", "th_d"], st)
            α, β = Index(["th_α", "th_β"], sp)
            x = Coordinate("th_x", st)
            V(n, k, p=upper) = Tensor(n, [k => p], x)
            φ = Tensor("th_φ", x)
            ∂(k, T) = Partial("∂", x, k => lower)(T)
            S(k, l) = SymmetricTensor("th_S", [k => upper, l => upper])
            F(k, l) = AntisymmetricTensor("th_F", [k => lower, l => lower])
            ψ(k, p) = Tensor("th_ψ", [k => p])
            exprs = [apply_derivative(TensorExpression(∂(a, ∂(b, φ * φ * V("th_A", a) * V("th_B", b))))),
                     S(a, b) * F(c, d) * V("th_A", c) * V("th_B", d) * V("th_B", a, lower) * V("th_A", b, lower) +
                     S(c, d) * F(a, b) * V("th_A", a) * V("th_B", b) * V("th_A", c, lower) * V("th_B", d, lower) +
                     V("th_A", a) * V("th_A", a, lower) * V("th_B", b) * V("th_B", b, lower) * V("th_A", c) * V("th_A", c, lower),
                     ψ(α, upper) * ψ(β, lower) * ψ(α, lower) * ψ(β, upper) + ψ(β, upper) * ψ(α, lower) * ψ(β, lower) * ψ(α, upper)]
            run() = [string(f(e)) for e in exprs for f in (simplify, hard_simplify, drop_zeros, e -> hard_simplify(e; findzeros=true))]
            old = Alakazam._THREAD_WORK[]
            seq, par = try
                Alakazam._THREAD_WORK[] = typemax(Int)
                s = run()
                Alakazam._THREAD_WORK[] = 0
                (s, run())
            finally
                Alakazam._THREAD_WORK[] = old
            end
            @test par == seq
        end
    end
end
