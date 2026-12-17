##############################################################################################
# Threads: _tmap shares the per-summand part of a pass, in order, only where it gains.
# Declarations (index sets, relations, ...) must not change during a pass
##############################################################################################

"""
Estimated work (ns) before a pass is shared with threads; 0 shares every pass of 4+ summands.
"""
const _THREAD_WORK = Ref(1_000_000)

# R given where f recurses: promote_op there calls the compiler at run time
"""
    _tmap(f, xs)

`map(f, xs)`, shared with other threads where it gains; same order and element type, and the first
error in order is the one thrown.
"""
function _tmap(f::F, xs, ::Type{R}=Base.promote_op(f, eltype(xs))) where {F,R}  #specialised on f, which it only passes on
    n = length(xs)
    out = Vector{R === Union{} ? Any : R}(undef, n)
    # one thread or few items: plain loop
    nt = Threads.nthreads()
    (nt == 1 || n < 4) && return _tmap_chunk!(out, f, xs, 1, n)
    work = _THREAD_WORK[]
    t0 = time_ns()
    @inbounds out[1] = f(xs[1])
    el = Int(time_ns() - t0)
    # clearly short: plain loop
    el * (n - 1) < work ÷ 2 && return _tmap_chunk!(out, f, xs, 2, n)
    # time up to a tenth of the bar, estimate the rest
    k = 1
    while el < work ÷ 10 && k < n
        k += 1
        @inbounds out[k] = f(xs[k])
        el = Int(time_ns() - t0)
    end
    rest = (n - k) * el ÷ k
    (n - k >= 2 && rest >= work && el ÷ k >= work ÷ 100) || return _tmap_chunk!(out, f, xs, k + 1, n)
    return _tmap_shared!(out, f, xs, k + 1, n)
end

function _tmap_chunk!(out, f::F, xs, lo::Int, hi::Int) where {F}
    @inbounds for k in lo:hi
        out[k] = f(xs[k])
    end
    return out
end

# items taken in order by the caller and by threads as they wake; earliest error wins
function _tmap_shared!(out, f::F, xs, lo::Int, n::Int) where {F}
    next = Threads.Atomic{Int}(lo)              #the first item not yet taken
    left = Threads.Atomic{Int}(n - lo + 1)      #items not yet done or given up
    err = Ref{Any}(nothing)                     #(item, error)
    lk = ReentrantLock()
    function take()
        while (a = Threads.atomic_add!(next, 1)) <= n
            try
                @inbounds out[a] = f(xs[a])
            catch e
                @lock lk (err[] === nothing || a < err[][1]) && (err[] = (a, e))
                c = Threads.atomic_xchg!(next, n + 1)
                c <= n && Threads.atomic_sub!(left, n - c + 1)
            end
            Threads.atomic_sub!(left, 1)
        end
    end
    for _ in 2:Threads.nthreads()
        Threads.@spawn take()
    end
    take()
    while left[] > 0
        yield()
    end
    err[] === nothing || throw(err[][2])
    return out
end
