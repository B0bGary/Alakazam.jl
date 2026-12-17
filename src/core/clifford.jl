##############################################################################################
# Gamma matrices with explicit spinor indices (GammaT), reduced symbolically in any dimension.
# No matrix is built: pieces go to a canonical basis, networks are multiplied out by Wick's theorem
##############################################################################################

"""
The Clifford algebra of vectors `V` on spinors `S`.
"""
struct CliffordRep
    V::IndexSet
    S::IndexSet
    η::Vector{Int}             #η^{aa}
    s1::Int
    orientation::Int
    sign::Int
    spinsym::Vector{Int}       #spinor symmetry of rank k at k + 1
    raise::Int                 #ε^{αγ}X_γ = raise X^α
    lowerc::Int                #X_β = lowerc ε_{βγ}X^γ
    ω::Complex{Int}            #γ^1⋯γ^d in odd d, 0 in even
end

const _CLIFFORD_REPS = Dict{NTuple{5,Any},CliffordRep}()
const _CLIFFORD_LOCK = ReentrantLock()

# D[key], or f() computed outside the lock and stored (nothing too); two threads missing at once may
# both compute it. hit and v apart: one variable assigned twice and captured would be boxed
@inline function _memo(f::F, D, key) where {F}
    hit = lock(() -> get(D, key, missing), _CLIFFORD_LOCK)
    hit === missing || return hit
    v = f()
    lock(() -> (D[key] = v), _CLIFFORD_LOCK)
    return v
end

# (s0, s1) of the charge conjugations in d dimensions
function _charge_symmetries(d::Int)
    N = 2^(d ÷ 2)
    ranks = isodd(d) ? (0:((d - 1) ÷ 2)) : (0:d)
    out = Tuple{Int,Int}[]
    for ε in (isodd(d) ? ((-1)^(d * (d - 1) ÷ 2),) : (1, -1))
        nsym = sum((binomial(d, k) for k in ranks if ε^k * (-1)^(k * (k - 1) ÷ 2) == 1); init=0)
        s0 = nsym == N * (N + 1) ÷ 2 ? 1 : -1
        push!(out, (s0, s0 * ε))
    end
    return out
end

"""
    clifford_representation(V, S; symmetric=nothing, orientation=1, sign=1)

The Clifford algebra `reduce_clifford` uses for vectors `V` on spinors `S`, nothing if there is
none.
"""
function clifford_representation(V::IndexSet, S::IndexSet; symmetric=nothing, orientation::Int=1, sign::Int=1)
    key = (V.name, S.name, symmetric === nothing ? 0 : symmetric, orientation, sign)
    lock(_CLIFFORD_LOCK) do
        haskey(_CLIFFORD_REPS, key) && return _CLIFFORD_REPS[key]
        # numeric dimensions only
        (V.range isa Int && S.range isa Int) || return nothing
        d, neg = V.range, V.signature[1]
        s0 = _pair_flip_sign(S)
        (s0 == 0 || S.range != 2^(d ÷ 2)) && return nothing
        allowed = _charge_symmetries(d)
        for s1 in (symmetric === nothing ? (1, -1) : (symmetric,))
            (s0, s1) in allowed || continue
            spinsym = [_spinor_symmetry(s0, s1, k) for k in 0:d]
            # gammas squaring to -1
            n = sign == 1 ? neg : d - neg
            ω = isodd(d) ? orientation * Complex{Int}(im)^n * Complex{Int}(-im)^(d ÷ 2) : zero(Complex{Int})
            # the form's conventions
            c, s = _form_conventions(S)
            rep = CliffordRep(V, S, [k <= neg ? -1 : 1 for k in 1:d], s1, orientation, sign, spinsym, s, s * c, ω)
            _CLIFFORD_REPS[key] = rep
            return rep
        end
        return nothing
    end
end

# spinor symmetry of rank k
_spinor_symmetry(s0, s1, k) = s0 * (s0 * s1)^k * (-1)^(k * (k - 1) ÷ 2)

# that symmetry where d and the form fix it, else 0
function _fixed_spinor_symmetry(k::Int, V::IndexSet, S::IndexSet)
    (V.range isa Int && S.range isa Int) || return 0
    d = V.range
    s0 = _pair_flip_sign(S)
    (s0 == 0 || S.range != 2^(d ÷ 2)) && return 0
    s1 = 0
    for (a, b) in _charge_symmetries(d)
        a == s0 || continue
        s1 == 0 || return 0
        s1 = b
    end
    return s1 == 0 ? 0 : _spinor_symmetry(s0, s1, k)
end

# (c, s): ε^{αγ}ε_{γβ} = c δ^α_β, ε^{αγ}X_γ = s X^α
function _form_conventions(S::IndexSet)
    claimed = IndexTypes[]
    α, β, γ = (begin x = _fresh_index(S, claimed); push!(claimed, x); x end for _ in 1:3)
    one(E) = (q = only(summands(TensorExpression(E))); q[1])
    c = one(simplify(generate_metric(α => upper, γ => upper) * generate_metric(γ => lower, β => lower)))
    X(p) = Tensor("_clifford_probe", [p])
    s = one(simplify(generate_metric(α => upper, γ => upper) * X(γ => lower)))
    return Int(c), Int(s)
end

##############################################################################################
# the factors of a Clifford part

_is_vector_index(p, rep) = p[1].index_set === rep.V
_is_spinor_index(p, rep) = p[1].index_set === rep.S

# vector slots, spinor slots
_vslots(g) = indices(g)[1:(end - 2)]
_sslots(g) = indices(g)[(end - 1):end]

# vector pair as metric or delta
_vector_pair(p, q) = p[2] == q[2] ? Metric([p, q]) : KroneckerDelta([p, q])

# ϵ with every index raised
_raised_levi(vs, es, rep::CliffordRep, claimed) = _raised_levi(vs, es, rep.V, claimed)
function _raised_levi(vs, es, V::IndexSet, claimed)
    fs = TensorSuperType[]
    up = IndexTypes[]
    for p in vs
        if p[2] == upper
            push!(up, p[1])
        else
            u = _fresh_index(V, claimed)
            push!(claimed, u)
            push!(up, u)
            push!(fs, Metric([p, u => lower]))
        end
    end
    pushfirst!(fs, EpsilonTensor([x => upper for x in vcat(up, es)]))
    return fs
end

# gamma element with its symmetries
_gamma_element(name, vs, s1, s2, rep) = GammaT(name, vs..., s1, s2, _gamma_tableaux(length(vs), rep)...)
function _gamma_tableaux(k, rep)
    tabs = YoungTableau[]
    k >= 2 && push!(tabs, generate_antisymmetric_tableau(k))
    s = rep.spinsym[k + 1]
    s == 0 || push!(tabs, YoungTableau(s == 1 ? [2] : [1, 1], [k + 1, k + 2]))
    return tabs
end

# gamma with its representation's symmetries
function _with_symmetries(g, rep)
    inds = indices(g)
    vs = [p for p in inds if _is_vector_index(p, rep)]
    ss = [p for p in inds if _is_spinor_index(p, rep)]
    new = GammaT(name(g), vs..., ss..., _gamma_tableaux(length(vs), rep)...)
    return (new == g && tableaux(new) == tableaux(g)) ? g : new
end

# spinor symmetry a rank-one gamma declares
function _declared_symmetry(ts)
    for t in ts
        t isa GammaTensorSuperType && clifford_rank(t) == 1 || continue
        for tab in tableaux(t)
            length(tab.index_assignment) == 2 || continue
            return length(tab.row_lengths) == 1 ? 1 : -1
        end
    end
    return nothing
end

# in the Clifford piece?
function _clifford_member(t, rep)
    t isa GammaTensorSuperType && return all(p -> _is_spinor_index(p, rep) || _is_vector_index(p, rep), indices(t))
    (t isa MetricSuperType || t isa KroneckerSuperType) || return false
    inds = indices(t)
    all(p -> _is_spinor_index(p, rep), inds) && return length(inds) == 2
    return all(p -> _is_vector_index(p, rep), inds) && (length(inds) == 2 || length(inds) == rep.V.range)
end

# (vector set, spinor set) of a gamma
function _gamma_sets(g)
    S = V = nothing
    for p in indices(g)
        _is_spinor_set(p[1]) ? (S = p[1].index_set) : (V = p[1].index_set)
    end
    return V, S
end

_is_levi(t, rep) = t isa EpsilonTensorSuperType && length(indices(t)) == rep.V.range > 2 &&
                   all(p -> _is_vector_index(p, rep), indices(t))

_coefficient(c::Number) = iszero(imag(c)) ? (isinteger(real(c)) ? Int(real(c)) : Rational{Int}(real(c))) :
                          Complex{Rational{Int}}(c)

##############################################################################################
# products of two gammas

# falling factorial
_falling(n, m) = m == 0 ? 1 : n < m ? 0 : prod((n - m + 1):n)

# antisymmetric column holding slot s, 0 if none
function _antisymmetric_run(t, s)
    tabs = tableaux(t)
    for (k, tab) in enumerate(tabs)
        (all(==(1), tab.row_lengths) && s in tab.index_assignment) || continue
        any(o -> o !== tab && any(in(tab.index_assignment), o.index_assignment), tabs) && return 0
        return k
    end
    return 0
end

# slot classes of ts[i] against ts[j]
function _gamma_slot_classes(ts, i, j, vs=_vslots(ts[i]))
    keys = Tuple{Int,Int,Bool}[]
    out = Vector{Int}(undef, length(vs))
    for (k, p) in enumerate(vs)
        key = (0, k, false)
        for m in eachindex(ts)
            (m == i || m == j) && continue
            s = findfirst(q -> q[1].uid == p[1].uid, indices(ts[m]))
            s === nothing && continue
            run = ts[m] isa OperatorSuperType ? 0 : _antisymmetric_run(ts[m], s)
            run == 0 || (key = (m, run, p[2] == upper))
            break
        end
        c = findfirst(==(key), keys)
        c === nothing && (push!(keys, key); c = length(keys))
        out[k] = c
    end
    return out
end

# Wick product of two gammas
function _wick(A, B, ca, cb, sign::Int, d::Int, closed::Bool)
    p, q = length(A), length(B)
    X = [findall(==(c), ca) for c in unique(ca)]
    Y = [findall(==(c), cb) for c in unique(cb)]
    nx, ny = length(X), length(Y)
    n = zeros(Int, nx, ny)
    row, col = zeros(Int, nx), zeros(Int, ny)
    out = Tuple{Int,Vector{TensorSuperType},Vector{IndexPair},Int}[]
    function visit(cell)
        if cell > nx * ny
            k = sum(row)
            left = p + q - 2k
            (left <= d && (!closed || left == 0 || (isodd(d) && left == d))) || return
            # multiplicity
            mult = prod((_falling(length(X[x]), row[x]) for x in 1:nx); init=1) *
                   prod((_falling(length(Y[y]), col[y]) for y in 1:ny); init=1) ÷ prod(factorial.(n); init=1)
            I, J = Int[], Int[]
            ua, ub = zeros(Int, nx), zeros(Int, ny)
            for x in 1:nx, y in 1:ny, _ in 1:n[x, y]
                ua[x] += 1
                ub[y] += 1
                push!(I, X[x][ua[x]])
                push!(J, Y[y][ub[y]])
            end
            ra = [a for a in 1:p if !(a in I)]
            rb = [b for b in 1:q if !(b in J)]
            order = vcat(Int[z for m in eachindex(I) for z in (I[m], p + J[m])], ra, p .+ rb)
            mets = TensorSuperType[_vector_pair(A[I[m]], B[J[m]]) for m in eachindex(I)]
            push!(out, (permutation_sign(order) * sign^k * mult, mets, vcat(A[ra], B[rb]), k))
            return
        end
        x, y = divrem(cell - 1, ny) .+ 1
        for v in 0:min(length(X[x]) - row[x], length(Y[y]) - col[y])
            n[x, y], row[x], col[y] = v, row[x] + v, col[y] + v
            visit(cell + 1)
            row[x], col[y] = row[x] - v, col[y] - v
        end
        n[x, y] = 0
    end
    visit(1)
    return out
end

# product of two joined gammas
function _clifford_product(A, B, ca, cb, sign::Int, d::Int, closed::Bool)
    C = [k for k in eachindex(A) if any(q -> q[1].uid == A[k][1].uid, B)]
    sharedB = [findfirst(q -> q[1].uid == A[k][1].uid, B) for k in reverse(C)]
    a1 = [k for k in eachindex(A) if !(k in C)]
    b1 = [k for k in eachindex(B) if !(k in sharedB)]
    m = length(C)
    s0 = permutation_sign(vcat(a1, C)) * permutation_sign(vcat(sharedB, b1)) * sign^m
    p, q = length(a1), length(b1)
    out = Tuple{Int,Vector{TensorSuperType},Vector{IndexPair}}[]
    for (s, mets, rest, j) in _wick(A[a1], B[b1], ca[a1], cb[b1], sign, d, closed)
        f = _falling(d - p - q + j, m)
        f == 0 || push!(out, (s0 * f * s, mets, rest))
    end
    return out
end

##############################################################################################
# the steps of a reduction

# move slot k to `level` by the form
function _gamma_at_level(g, k, level, claimed)
    inds = indices(g)
    inds[k][2] == level && return (1, TensorSuperType[], g)
    s, metric, slot = _level_bridge(inds[k], claimed)
    ninds = copy(inds)
    ninds[k] = slot
    return (s, TensorSuperType[metric], GammaT(name(g), ninds..., tableaux(g)...))
end

# swap spinor slots
function _swapped(g, rep)
    vs, (s1, s2) = _vslots(g), _sslots(g)
    return (rep.spinsym[length(vs) + 1], _gamma_element(name(g), vs, s2, s1, rep))
end

_with_level(g, k, level) = GammaT(name(g), (i == k ? p[1] => level : p for (i, p) in enumerate(indices(g)))..., tableaux(g)...)

# dual of a high rank in odd d
function _dualised(g, rep, claimed)
    vs, (s1, s2) = _vslots(g), _sslots(g)
    m = rep.V.range - length(vs)
    es = IndexTypes[]
    for _ in 1:m
        e = _fresh_index(rep.V, claimed)
        push!(claimed, e)
        push!(es, e)
    end
    fs = _raised_levi(vs, es, rep, claimed)
    push!(fs, _fierz_element(name(g), [e => lower for e in es], s1, s2, rep))
    return (rep.ω * rep.sign^m * (-1)^(m * (m - 1) ÷ 2) // factorial(m), fs)
end

# flatten factors (a literal recompiles per type mix)
function _factors(@nospecialize(parts...))
    fs = TensorSuperType[]
    for p in parts
        p isa TensorSuperType ? push!(fs, p) : append!(fs, p)
    end
    return fs
end

# `new` beside ts minus skip
function _with(c, new, ts, skip)
    fs = collect(TensorSuperType, new)
    for k in eachindex(ts)
        k in skip || push!(fs, ts[k])
    end
    return CoeffPair(_coefficient(c), TensorTerm(fs))
end
_with(r::TensorExpression, ts, skip) = isZeroTens(r) ? CoeffPair[] : CoeffPair[_with(c, terms(t), ts, skip) for (c, t) in summands(r)]

# one reduction step, nothing if none applies
function _clifford_step(tt::TensorTerm, rep)
    ts = terms(tt)
    d, N = rep.V.range, rep.S.range
    isgam(t) = t isa GammaTensorSuperType && _clifford_member(t, rep)
    joined(s, t) = any(p -> any(q -> q[1].uid == p[1].uid, indices(t)), indices(s))
    claimed() = (c = IndexTypes[]; collect_indices!(c, tt); c)
    # vector and spinor pairs
    vpair(t) = (t isa KroneckerSuperType || t isa SymMetricSuperType) && length(indices(t)) == 2 &&
               all(p -> _is_vector_index(p, rep), indices(t))
    spair(t) = (t isa KroneckerSuperType || t isa MetricSuperType) && length(indices(t)) == 2 &&
               all(p -> _is_spinor_index(p, rep), indices(t))
    # repeated vector index: zero
    any(t -> isgam(t) && !allunique(p[1].uid for p in _vslots(t)), ts) && return CoeffPair[]
    # contract pairs
    for j in eachindex(ts)
        t = ts[j]
        ispair = spair(t) ? spair : vpair(t) ? vpair : nothing
        ispair === nothing && continue
        k = findfirst(i -> i != j && joined(t, ts[i]) && (isgam(ts[i]) || ispair(ts[i])), eachindex(ts))
        k === nothing && continue
        sub = TensorExpression(TensorTerm(TensorSuperType[ts[k], t]))
        r = TensorExpression(t isa KroneckerSuperType ? eliminate_kronecker(sub) : contract_metrics(sub, typeof(t)))
        r == sub && continue
        return _with(r, ts, (j, k))
    end
    # ϵ: zero if an index repeats, else raised
    for j in eachindex(ts)
        _is_levi(ts[j], rep) || continue
        inds = indices(ts[j])
        allunique(p[1].uid for p in inds) || return CoeffPair[]
        any(k -> vpair(ts[k]) && all(p -> any(q -> q[1].uid == p[1].uid, inds), indices(ts[k])), eachindex(ts)) &&
            return CoeffPair[]
        any(p -> p[2] == lower, inds) && return [_with(1, _raised_levi(collect(inds), IndexTypes[], rep, claimed()), ts, (j,))]
    end
    # gamma traces
    for j in eachindex(ts)
        isgam(ts[j]) || continue
        s1, s2 = _sslots(ts[j])
        s1[1].uid == s2[1].uid || continue
        k = length(_vslots(ts[j]))
        c = (s1[2] == lower ? 1 : _pair_flip_sign(rep.S)) * N
        k == 0 && return [_with(c, TensorSuperType[], ts, (j,))]
        (isodd(d) && k == d) || return CoeffPair[]
        return [_with(c * rep.ω, _raised_levi(_vslots(ts[j]), IndexTypes[], rep, claimed()), ts, (j,))]
    end
    # two gammas joined along a spinor index
    for i in eachindex(ts), j in eachindex(ts)
        (i < j && isgam(ts[i]) && isgam(ts[j])) || continue
        sj = (_sslots(ts[j])[1][1].uid, _sslots(ts[j])[2][1].uid)
        u = findfirst(p -> p[1].uid in sj, _sslots(ts[i]))
        u === nothing && continue
        u = _sslots(ts[i])[u][1].uid
        g1, g2, c = ts[i], ts[j], 1
        # u: column of the first, row of the second
        _sslots(g1)[1][1].uid == u && ((s, g1) = _swapped(g1, rep); c *= s)
        _sslots(g2)[2][1].uid == u && ((s, g2) = _swapped(g2, rep); c *= s)
        # joined pair upper on the first
        flip = _pair_flip_sign(rep.S)
        if _sslots(g1)[2][2] == lower
            g1, g2, c = _with_level(g1, length(indices(g1)), upper), _with_level(g2, length(indices(g2)) - 1, lower), c * flip
        end
        closed = _sslots(g1)[1][1].uid == _sslots(g2)[2][1].uid
        if closed && _sslots(g1)[1][2] == upper
            g1, g2, c = _with_level(g1, length(indices(g1)) - 1, lower), _with_level(g2, length(indices(g2)), upper), c * flip
        end
        # outer slots in matrix form
        cl = claimed()
        (ca, fa, g1) = _gamma_at_level(g1, length(indices(g1)) - 1, lower, cl)
        (cb, fb, g2) = _gamma_at_level(g2, length(indices(g2)), upper, cl)
        x, y = _sslots(g1)[1], _sslots(g2)[2]
        out = CoeffPair[]
        for (s, mets, rest) in _clifford_product(_vslots(g1), _vslots(g2), _gamma_slot_classes(ts, i, j), _gamma_slot_classes(ts, j, i),
                                                 rep.sign, d, closed)
            if closed                    #trace
                isempty(rest) ? push!(out, _with(c * s * N, mets, ts, (i, j))) :
                    push!(out, _with(c * s * N * rep.ω, vcat(mets, _raised_levi(rest, IndexTypes[], rep, copy(cl))), ts, (i, j)))
            else
                push!(out, _with(c * ca * cb * s, _factors(mets, _fierz_element(name(g1), rest, x, y, rep), fa, fb), ts, (i, j)))
            end
        end
        return out
    end
    # odd d: dualise high ranks
    if isodd(d)
        for j in eachindex(ts)
            isgam(ts[j]) && length(_vslots(ts[j])) > (d - 1) ÷ 2 || continue
            cl = claimed()
            g, c, fs = ts[j], 1, TensorSuperType[]
            if length(_vslots(g)) == d
                (c1, f1, g) = _gamma_at_level(g, d + 1, lower, cl)
                (c2, f2, g) = _gamma_at_level(g, d + 2, upper, cl)
                c, fs = c1 * c2, vcat(f1, f2)
            end
            (cd, fd) = _dualised(g, rep, cl)
            return [_with(c * cd, vcat(fd, fs), ts, (j,))]
        end
    end
    # two ϵ
    return _levi_pair(tt, rep)
end

# slot bijections up to order within classes
function _class_bijections(ca, cb)
    X = [findall(==(c), ca) for c in unique(ca)]
    Y = [findall(==(c), cb) for c in unique(cb)]
    room = length.(Y)
    n = zeros(Int, length(X), length(Y))
    w = prod((factorial(length(Z)) for Z in vcat(X, Y)); init=1)
    out = Tuple{Int,Vector{Int}}[]
    function place(x, y, left)
        if x > length(X)
            σ, used = zeros(Int, length(ca)), zeros(Int, length(Y))
            for x2 in eachindex(X)
                k = 0
                for y2 in eachindex(Y), _ in 1:n[x2, y2]
                    σ[X[x2][k += 1]] = Y[y2][used[y2] += 1]
                end
            end
            push!(out, (w ÷ prod(factorial.(n); init=1), σ))
        elseif y == length(Y)
            left <= room[y] || return
            n[x, y], room[y] = left, room[y] - left
            place(x + 1, 1, x < length(X) ? length(X[x + 1]) : 0)
            n[x, y], room[y] = 0, room[y] + left
        else
            for v in 0:min(left, room[y])
                n[x, y], room[y] = v, room[y] - v
                place(x, y + 1, left - v)
                n[x, y], room[y] = 0, room[y] + v
            end
        end
    end
    isempty(X) ? push!(out, (1, Int[])) : place(1, 1, length(X[1]))
    return out
end

# ϵϵ as deltas
function _levi_pair(tt::TensorTerm, rep)
    ts = terms(tt)
    ls = findall(t -> _is_levi(t, rep), ts)
    length(ls) < 2 && return nothing
    best = nothing
    for i in ls, j in ls
        i < j || continue
        I1, I2 = indices(ts[i]), indices(ts[j])
        links, joins = Tuple{Int,Int}[], Int[]
        for (x, p) in enumerate(I1)
            y = findfirst(q -> q[1].uid == p[1].uid, I2)
            if y === nothing
                m = findfirst(k -> k != i && k != j && !(k in joins) && (ts[k] isa SymMetricSuperType || ts[k] isa KroneckerSuperType) &&
                                   length(indices(ts[k])) == 2 && count(q -> q[1].uid == p[1].uid, indices(ts[k])) == 1, eachindex(ts))
                m === nothing && continue
                o = only(q for q in indices(ts[m]) if q[1].uid != p[1].uid)
                y = findfirst(q -> q[1].uid == o[1].uid, I2)
                y === nothing && continue
                push!(joins, m)
            end
            push!(links, (x, y))
        end
        (best === nothing || length(links) > length(best[3])) && (best = (i, j, links, joins))
    end
    i, j, links, joins = best
    I1, I2 = indices(ts[i]), indices(ts[j])
    L1, L2 = first.(links), last.(links)
    R1 = [x for x in eachindex(I1) if !(x in L1)]
    R2 = [y for y in eachindex(I2) if !(y in L2)]
    B = _class_bijections(_gamma_slot_classes(ts, i, j, I1[R1]), _gamma_slot_classes(ts, j, i, I2[R2]))
    length(B) > 5040 && return nothing
    s = permutation_sign(vcat(L1, R1)) * permutation_sign(vcat(L2, R2)) * prod(rep.η) * factorial(length(links))
    skip = (i, j, joins...)
    return CoeffPair[_with(s * mult * permutation_sign(σ), TensorSuperType[_vector_pair(I1[R1[m]], I2[R2[σ[m]]]) for m in eachindex(R1)], ts, skip)
                     for (mult, σ) in B]
end

##############################################################################################
# Fierz rearrangements

# sign of the rank-0 identity at levels (l1, l2)
function _rank0_factor(rep, l1, l2)
    s0 = _pair_flip_sign(rep.S)
    (l1, l2) == (lower, upper) && return 1
    (l1, l2) == (upper, lower) && return s0
    return l1 == lower ? rep.lowerc * s0 : rep.raise
end
# delta or form <-> rank-0 gamma
function _as_rank0(t, rep, nm)
    t isa GammaTensorSuperType && return (1, t)
    p, q = indices(t)
    # a delta's lower index is the row
    s = _mixed_form_sign(t)
    (s != 0 || t isa KroneckerSuperType) && p[2] == upper && ((p, q) = (q, p))
    return ((s == 0 ? 1 : s) * _rank0_factor(rep, p[2], q[2]), _gamma_element(nm, IndexPair[], p, q, rep))
end
function _from_rank0(g, rep)
    p, q = _sslots(g)
    p[2] != q[2] && return _rank0_factor(rep, p[2], q[2]) * KroneckerDelta([p, q])
    return _rank0_factor(rep, p[2], q[2]) * generate_metric(p, q)
end

# fierz: rearrange the first pair of chain ends split over two chains
function _fierz_step(tt::TensorTerm, rep, nm, rank=nothing)
    ts = terms(tt)
    chain(t) = _clifford_member(t, rep) && count(p -> _is_spinor_index(p, rep), indices(t)) == 2
    ends = [(p, j) for j in eachindex(ts) if chain(ts[j]) for p in indices(ts[j]) if _is_spinor_index(p, rep)]
    # order the chain ends
    others = [j for j in eachindex(ts) if !chain(ts[j])]
    function place(p)
        for (o, j) in enumerate(others)
            s = findfirst(q -> q[1].uid == p[1].uid, indices(ts[j]))
            s === nothing || return (0, o, s, "", "")
        end
        rank === nothing || !haskey(rank, p[1].uid) || return (1, rank[p[1].uid], 0, "", "")
        return (1, 0, 0, p[1].index_set.name, p[1].name)
    end
    sort!(ends, by=e -> place(e[1]))
    m = findfirst(m -> ends[m][2] != ends[m + 1][2], 1:2:(length(ends) - 1))
    m === nothing && return nothing
    m = 2m - 1
    (e1, j1), (e2, j2) = ends[m], ends[m + 1]
    cl = IndexTypes[]
    collect_indices!(cl, tt)
    cA, A = _as_rank0(ts[j1], rep, nm)
    cB, B = _as_rank0(ts[j2], rep, nm)
    c = cA * cB
    # e1 row of A, e2 column of B, columns raised
    _sslots(A)[1][1].uid == e1[1].uid || ((s, A) = _swapped(A, rep); c *= s)
    _sslots(B)[2][1].uid == e2[1].uid || ((s, B) = _swapped(B, rep); c *= s)
    (ca, fa, A) = _gamma_at_level(A, length(indices(A)), upper, cl)
    (cb, fb, B) = _gamma_at_level(B, length(indices(B)), upper, cl)
    c *= ca * cb
    a, b = _sslots(A)[2], _sslots(B)[2]
    vA, vB = _vslots(A), _vslots(B)
    d, N, r = rep.V.range, rep.S.range, length(vA)
    fresh(n, cl, set=rep.V) = [begin x = _fresh_index(set, cl); push!(cl, x); x end for _ in 1:n]
    out = CoeffPair[]
    perm = length(vB) == r ? [findfirst(q -> q[1].uid == p[1].uid, vB) for p in vA] : nothing
    if perm !== nothing && all(!isnothing, perm) && allunique(perm)
        F = fierz_matrix(d; sign=rep.sign)
        c *= permutation_sign(perm) * factorial(r)
        for s in 0:(size(F, 1) - 1)
            iszero(F[r + 1, s + 1]) && continue
            cs = fresh(s, copy(cl))
            X = _gamma_element(nm, [x => upper for x in cs], _sslots(A)[1], b, rep)
            Y = _gamma_element(nm, [x => lower for x in cs], _sslots(B)[1], a, rep)
            push!(out, _with(c * F[r + 1, s + 1] // factorial(s), _factors(X, Y, fa, fb), ts, (j1, j2)))
        end
        return out
    end
    u, v = fresh(2, cl, rep.S)
    A = GammaT(name(A), vA..., _sslots(A)[1], u => upper, tableaux(A)...)
    B = GammaT(name(B), vB..., _sslots(B)[1], v => upper, tableaux(B)...)
    for k in (isodd(d) ? (0:((d - 1) ÷ 2)) : (0:d))
        cs = fresh(k, copy(cl))
        w = (-1)^(k * (k - 1) ÷ 2) * rep.sign^k
        X = _gamma_element(nm, [x => upper for x in cs], u => lower, b, rep)
        Y = _gamma_element(nm, [x => lower for x in cs], v => lower, a, rep)
        push!(out, _with(c // (N * factorial(k) * w), _factors(A, X, B, Y, fa, fb), ts, (j1, j2)))
    end
    return out
end

##############################################################################################
# the canonical basis of a piece

const _CLIFFORD_RESULTS = Dict{Any,Any}()
const _CLIFFORD_BASES = Dict{Any,Any}()
const _CX = Complex{Rational{BigInt}}

_rep_key(rep::CliffordRep) = (rep.V.name, rep.S.name, rep.s1, rep.orientation, rep.sign)

# the perfect matchings of a list
function _matchings(xs)
    isempty(xs) && return [Tuple{eltype(xs),eltype(xs)}[]]
    out = Vector{Tuple{eltype(xs),eltype(xs)}}[]
    for j in 2:length(xs)
        rest = [xs[k] for k in eachindex(xs) if k != 1 && k != j]
        for m in _matchings(rest)
            push!(out, vcat([(xs[1], xs[j])], m))
        end
    end
    return out
end
_subsets(xs) = [[xs[k] for k in eachindex(xs) if (m >> (k - 1)) & 1 == 1] for m in 0:(2^length(xs) - 1)]

# ways to place the free vector slots
function _vector_splits(vs, npairs, rep)
    d = rep.V.range
    kmax = isodd(d) ? (d - 1) ÷ 2 : d
    out = []
    function rec(k, left, chosen)
        if k > npairs
            for lev in (length(left) >= d && isodd(d) ? [nothing; collect(Iterators.filter(s -> length(s) == d, _subsets(left)))] : [nothing])
                rest = lev === nothing ? left : [x for x in left if !(x in lev)]
                iseven(length(rest)) || continue
                for m in _matchings(rest)
                    push!(out, (copy(chosen), lev, m))
                end
            end
            return
        end
        for W in _subsets(left)
            length(W) <= (isodd(d) ? d : kmax) || continue
            push!(chosen, W)
            rec(k + 1, [x for x in left if !(x in W)], chosen)
            pop!(chosen)
        end
    end
    rec(1, vs, Vector{Vector{Int}}())
    return out
end

# candidate structures, simplest first
function _candidates(sp, vp, rep, name)
    d = rep.V.range
    kmax = isodd(d) ? (d - 1) ÷ 2 : d
    out = []
    # own pairs apart from the free slots
    slots = IndexTypes[p[1] for p in vcat(sp, vp)]
    for pairing in _matchings(collect(eachindex(sp)))
        for (Ws, lev, ms) in _vector_splits(collect(eachindex(vp)), length(pairing), rep)
            claimed = copy(slots)
            fs = TensorSuperType[]
            nonzero = 0
            rank = 0
            for ((i, j), W) in zip(pairing, Ws)
                s1, s2 = sp[i], sp[j]
                if isempty(W)
                    push!(fs, s1[2] == s2[2] ? generate_metric(s1, s2) : KroneckerDelta([s1, s2]))
                elseif length(W) <= kmax
                    push!(fs, _gamma_element(name, [vp[w] for w in W], s1, s2, rep))
                    nonzero += 1
                    rank += length(W)
                else                                    #its dual: ε^{W e…} Γ_{e…}
                    es = IndexTypes[]
                    for _ in 1:(d - length(W))
                        e = _fresh_index(rep.V, claimed)
                        push!(claimed, e)
                        push!(es, e)
                    end
                    append!(fs, _raised_levi([vp[w] for w in W], es, rep, claimed))
                    push!(fs, _gamma_element(name, [e => lower for e in reverse(es)], s1, s2, rep))
                    nonzero += 1
                    rank += d - length(W)
                end
            end
            lev === nothing || append!(fs, _raised_levi([vp[w] for w in lev], IndexTypes[], rep, claimed))
            for (x, y) in ms
                push!(fs, _vector_pair(vp[x], vp[y]))
            end
            push!(out, ((nonzero, rank, lev === nothing ? 0 : 1), fs, (pairing, Ws, lev, ms)))
        end
    end
    sort!(out, by=first)
    return Vector{TensorSuperType}[c[2] for c in out], Any[c[3] for c in out]
end

# a candidate's recipe under a slot permutation, with sign
function _permuted_recipe(rec, σs, σv, sp, rep)
    pairing, Ws, lev, ms = rec
    d = rep.V.range
    kmax = isodd(d) ? (d - 1) ÷ 2 : d
    sgn = 1
    pairs = Tuple{Int,Int}[]
    subsets = Vector{Int}[]
    for ((i, j), W) in zip(pairing, Ws)
        a, b = σs[i], σs[j]
        V = [σv[w] for w in W]
        p = sortperm(V)
        sgn *= permutation_sign(p)
        if a > b
            a, b = b, a
            k = length(W) <= kmax ? length(W) : d - length(W)
            (k == 0 && sp[a][2] != sp[b][2]) || (sgn *= rep.spinsym[k + 1])
        end
        push!(pairs, (a, b))
        push!(subsets, V[p])
    end
    o = sortperm(pairs)
    newlev = nothing
    if lev !== nothing
        L = [σv[w] for w in lev]
        p = sortperm(L)
        sgn *= permutation_sign(p)
        newlev = L[p]
    end
    newms = sort!([minmax(σv[x], σv[y]) for (x, y) in ms])
    return (pairs[o], subsets[o], newlev, newms), sgn
end

# recipes of a spanning set
function _spanning(sp, vp, rep)
    d = rep.V.range
    kmax = isodd(d) ? (d - 1) ÷ 2 : d
    m, nv = length(sp) ÷ 2, length(vp)
    recipes = Any[]
    for ks in Iterators.product((0:kmax for _ in 1:m)...), levi in (false, true)
        for at in Iterators.product((0:(m + (levi ? 1 : 0)) for _ in 1:nv)...)
            pool = Int[f for f in 1:nv if at[f] == 0]
            iseven(length(pool)) || continue
            r = [ks[i] - count(==(i), at) for i in 1:m]
            any(<(0), r) && continue
            for ls in (levi ? _compositions(d - count(==(m + 1), at), r) : [zeros(Int, m)])
                for n in _symmetric_fills(r .- ls), M in _matchings(pool)
                    push!(recipes, (collect(ks), collect(at), levi, ls, n, M))
                end
            end
        end
    end
    return recipes
end
# compositions of total under caps
function _compositions(total, caps)
    out = Vector{Int}[]
    l = zeros(Int, length(caps))
    function rec(i, t)
        i > length(caps) && (t == 0 && push!(out, copy(l)); return)
        for v in 0:min(t, caps[i])
            l[i] = v
            rec(i + 1, t - v)
        end
        l[i] = 0
    end
    total >= 0 && rec(1, total)
    return out
end
# symmetric fills with row sums `left`
function _symmetric_fills(left)
    m = length(left)
    ps = [(i, j) for i in 1:m for j in (i + 1):m]
    out = Base.Matrix{Int}[]
    n, left = zeros(Int, m, m), copy(left)
    function rec(k)
        k > length(ps) && (all(iszero, left) && push!(out, copy(n)); return)
        i, j = ps[k]
        for v in 0:min(left[i], left[j])
            n[i, j] = n[j, i] = v
            left[i] -= v
            left[j] -= v
            rec(k + 1)
            left[i] += v
            left[j] += v
        end
        n[i, j] = n[j, i] = 0
    end
    rec(1)
    return out
end
function _spanning_structure(recipe, sp, vp, rep, name)
    ks, at, levi, ls, n, M = recipe
    m = length(ks)
    claimed = IndexTypes[p[1] for p in vcat(sp, vp)]
    fresh() = (x = _fresh_index(rep.V, claimed); push!(claimed, x); x)
    slots = [IndexPair[vp[f] for f in eachindex(vp) if at[f] == i] for i in 1:m]
    fs = TensorSuperType[]
    for i in 1:m, j in (i + 1):m, _ in 1:n[i, j]
        e = fresh()
        push!(slots[i], e => upper)
        push!(slots[j], e => lower)
    end
    if levi
        es = IndexTypes[]
        for i in 1:m, _ in 1:ls[i]
            e = fresh()
            push!(slots[i], e => lower)
            push!(es, e)
        end
        append!(fs, _raised_levi([vp[f] for f in eachindex(vp) if at[f] == m + 1], es, rep, claimed))
    end
    for (x, y) in M
        push!(fs, _vector_pair(vp[x], vp[y]))
    end
    for i in 1:m
        s1, s2 = sp[2i - 1], sp[2i]
        push!(fs, isempty(slots[i]) ? (s1[2] == s2[2] ? generate_metric(s1, s2) : KroneckerDelta([s1, s2])) :
                                      _gamma_element(name, slots[i], s1, s2, rep))
    end
    return fs
end

# ⟨A, B⟩ as a number, nothing if it does not reduce to one
function _pair_value(A, B, free, rep, name)
    taken = IndexTypes[]
    foreach(t -> collect_indices!(taken, t), A)
    foreach(t -> collect_indices!(taken, t), B)
    # join B's free slots to A's
    ren = Dict{IndexPair,IndexPair}()
    links = TensorSuperType[]
    for p in free
        if !_can_raise_lower(p[1].index_set)
            ren[p] = p[1] => op_pos(p[2])
            continue
        end
        q = _fresh_index(p[1].index_set, taken)
        push!(taken, q)
        ren[p] = q => p[2]
        push!(links, generate_metric(p[1] => op_pos(p[2]), q => op_pos(p[2])))
    end
    t = copy(TensorExpression(TensorTerm(collect(TensorSuperType, B))))
    keep = IndexTypes[]
    foreach(t -> collect_indices!(keep, t), A)
    append!(keep, [q[1] for q in values(ren)])
    rename_dummies_excluded!(t, keep)
    set_indices_deep!(t, ren)
    cb, tb = only(summands(t))
    net = TensorTerm(_factors(A, terms(tb), links))
    out = rep === nothing ? CoeffPair[CoeffPair(cb, net)] : first(_reduce_steps(cb, net, rep, name, false, false))
    isempty(out) && return 0
    r = simplify(TensorExpression(out))
    # simplify until stable
    for _ in 1:4
        (isZeroTens(r) || all(q -> isempty(terms(q[2])), summands(r))) && break
        r2 = simplify(r)
        r2 == r && break
        r = r2
    end
    isZeroTens(r) && return 0
    q = summands(r)
    (length(q) == 1 && isempty(terms(q[1][2]))) || return nothing
    return q[1][1]
end

# the basis for free slots sp, vp, cached
function _basis(sp, vp, rep, name)
    sig = (_rep_key(rep), name, [(p[1].index_set.name, p[2]) for p in vcat(sp, vp)])
    return _memo(_CLIFFORD_BASES, sig) do
        recipes = _spanning(sp, vp, rep)
        C, _ = _candidates(sp, vp, rep, name)
        length(recipes) * (length(C) + length(recipes)) > 20_000 && return nothing
        E = [_spanning_structure(r, sp, vp, rep, name) for r in recipes]
        X = vcat(C, E)
        M = Base.Matrix{Any}(undef, length(E), length(X))
        for i in eachindex(E), k in eachindex(X)
            v = _pair_value(E[i], X[k], vcat(sp, vp), rep, name)
            v === nothing && return nothing
            M[i, k] = v
        end
        b = _column_basis(M, _CX)
        (recipes, b.cols, b)
    end
end

# connected Clifford pieces
function _clifford_components(ts, members)
    comp = collect(eachindex(ts))
    find(x) = comp[x] == x ? x : (comp[x] = find(comp[x]))
    for a in members, b in members
        a < b || continue
        ua = Set(p[1].uid for p in indices(ts[a]))
        any(p -> p[1].uid in ua, indices(ts[b])) && (comp[find(a)] = find(b))
    end
    groups = Dict{Int,Vector{Int}}()
    for a in members
        push!(get!(groups, find(a), Int[]), a)
    end
    return [sort(g) for g in values(groups) if any(k -> ts[k] isa GammaTensorSuperType, g)]
end

# free indices of a piece
function _free_slots(factors)
    all = IndexPair[p for t in factors for p in indices(t)]
    return IndexPair[p for p in all if count(q -> q[1].uid == p[1].uid, all) == 1]
end

# worth reducing?
function _reducible(factors, rep)
    length(factors) > 1 && return true
    t = factors[1]
    inds = indices(t)
    length(unique(p[1].uid for p in inds)) < length(inds) && return true
    isodd(rep.V.range) && clifford_rank(t) > (rep.V.range - 1) ÷ 2 && return true
    return false
end

# cache key of a piece
function _piece_key(factors, free)
    key = UInt64[]
    pairs = Dict{UInt64,UInt64}()
    for t in factors
        push!(key, t isa GammaTensorSuperType ? 0x1 : t isa KroneckerSuperType ? 0x2 : t isa SymMetricSuperType ? 0x3 : 0x4)
        push!(key, UInt64(length(indices(t))))
        for p in indices(t)
            f = findfirst(q -> q[1].uid == p[1].uid, free)
            if f !== nothing
                push!(key, 0x100 + UInt64(f))
            else
                push!(key, 0x10000 + get!(pairs, p[1].uid, UInt64(length(pairs) + 1)))
            end
            push!(key, p[2] == upper ? 0x1 : 0x0)
            push!(key, hash(p[1].index_set.name))
        end
    end
    return key
end

# a piece in the canonical basis, cached
function _reduce_piece(factors, rep, name)
    free = sort!(_free_slots(factors), by=p -> (p[1].index_set.name, p[1].name))
    sp = [p for p in free if _is_spinor_index(p, rep)]
    vp = [p for p in free if _is_vector_index(p, rep)]
    (isodd(length(sp)) || length(sp) > 6 || length(vp) > 6) && return nothing
    key = (_rep_key(rep), name, _piece_key(factors, free))
    stored = _memo(_CLIFFORD_RESULTS, key) do
        b = _basis(sp, vp, rep, name)
        b === nothing && return nothing
        recipes, keep, cb = b
        E = [_spanning_structure(r, sp, vp, rep, name) for r in recipes]
        g = Any[_pair_value(e, factors, free, rep, name) for e in E]
        c = any(isnothing, g) ? nothing : _in_basis(cb, Vector{_CX}(g))
        c === nothing && return nothing
        C, _ = _candidates(sp, vp, rep, name)
        (free, [(c[j], keep[j] <= length(C) ? C[keep[j]] : E[keep[j] - length(C)]) for j in eachindex(keep) if !iszero(c[j])])
    end
    stored === nothing && return nothing
    was, res = stored
    # rename to this piece's free slots
    ren = Dict{IndexPair,IndexPair}()
    for (p, q) in zip(was, free), pos in (upper, lower)
        ren[p[1] => pos] = q[1] => pos
    end
    out = zero()
    for (c, fs) in res
        t = copy(TensorExpression(prod(fs; init=1)))
        # own pairs off the free names
        rename_dummies_excluded!(t, IndexTypes[p[1] for p in free])
        set_indices_deep!(t, ren)
        out += _coefficient(c) * t
    end
    return out
end

# pieces of a term in the canonical basis
function _pieces_in_basis(ts, rep, nm, fierz)
    members = [j for j in eachindex(ts) if _clifford_member(ts[j], rep)]
    comps = fierz ? (isempty(members) ? Vector{Int}[] : [members]) : _clifford_components(ts, members)
    taken = IndexTypes[]
    foreach(t -> collect_indices!(taken, t), ts)
    acc, used, whole = TensorExpression(1), Int[], true
    for comp in comps
        factors = ts[comp]
        (fierz || _reducible(factors, rep)) || continue
        r = _reduce_piece(factors, rep, nm)
        if r === nothing
            whole = false
            continue
        end
        r = rename_dummies_excluded(r, taken)
        collect_indices!(taken, r)
        acc = acc * r
        append!(used, comp)
    end
    isempty(used) && return (nothing, false)
    return (acc * prod((ts[j] for j in eachindex(ts) if !(j in used)); init=1), whole)
end

"""
    fierz_matrix(d; sign=1)

The Fierz matrix in `d` dimensions, `F[r+1, s+1]` = F[r, s]:

    Σ_{A of rank r} (Γ^A)_α{}^β (Γ_A)_γ{}^δ = Σ_s F[r, s] Σ_{B of rank s} (Γ^B)_α{}^δ (Γ_B)_γ{}^β
"""
function fierz_matrix(d::Integer; sign::Int=1)
    N = 2^(d ÷ 2)
    ranks = isodd(d) ? (0:((d - 1) ÷ 2)) : (0:d)
    w(k) = (-1)^(k * (k - 1) ÷ 2) * sign^k
    c(r, s) = w(r) * sum(((-1)^(r * s - j) * binomial(s, j) * binomial(d - s, r - j) for j in 0:min(r, s)); init=0)
    return [c(r, s) // (N * w(s)) for r in ranks, s in ranks]
end

"""
    reduce_clifford(E; symmetric=nothing, orientation=1, sign=1, fierz=false)

Reduce gammas with explicit spinor indices symbolically, each piece in a canonical basis of its
free indices (so Fierz and Schouten identities hold). `sign`: {γ^a, γ^b} = 2 sign η^{ab};
`symmetric` and `orientation` fix the conventions; `fierz` makes a term's gammas one piece.
"""
function reduce_clifford(E::Tensorial; symmetric=nothing, orientation::Int=1, sign::Int=1, fierz::Bool=false)
    # representation per term
    rep_of(ts) = _rep_of(ts, symmetric, orientation, sign)
    S0 = summands(TensorExpression(E))
    g = findfirst(s -> any(t -> t isa GammaTensorSuperType, terms(s[2])), S0)
    default = fierz && g !== nothing ? rep_of(terms(S0[g][2])) : (nothing, "")
    out = CoeffPair[]
    changed = false
    for (c, tt) in S0
        rep, nm = rep_of(terms(tt))
        rep === nothing && ((rep, nm) = default)
        if rep === nothing
            push!(out, CoeffPair(c, tt))
            continue
        end
        ts = TensorSuperType[t isa GammaTensorSuperType && _clifford_member(t, rep) ? _with_symmetries(t, rep) : t for t in terms(tt)]
        changed |= any(k -> ts[k] !== terms(tt)[k], eachindex(ts))
        r, ch = _reduce_steps(c, TensorTerm(ts), rep, nm, fierz, true)
        changed |= ch
        append!(out, r)
    end
    # drop traceless traces
    changed || return isempty(TRACELESS) ? TensorExpression(E) : _drop_traces(TensorExpression(E), TRACELESS)
    out = filter(q -> !isZero(q[1]), out)
    isempty(out) && return zero()
    R = TensorExpression(out)
    return isempty(TRACELESS) ? R : _drop_traces(R, TRACELESS)
end

"""
    fierz_expand(X, p, q; symmetric=nothing, orientation=1, sign=1, ranks=nothing, vectors=nothing, name=nothing)

`X` expanded on its spinor indices `p`, `q` in the Clifford basis,
X = Σ_k (1/k!) Γ^{c1…ck}{}_{pq} X_{c1…ck}. `ranks` keeps some ranks; `vectors` gives the vector set
if `X` has no gamma.

    fierz_expand(KroneckerDelta([α => lower, β => upper]) * KroneckerDelta([γ => lower, δ => upper]), α, δ; vectors=V)
"""
function fierz_expand(X::Tensorial, p::IndexSuperType, q::IndexSuperType; symmetric=nothing, orientation::Int=1,
                      sign::Int=1, ranks=nothing, vectors::Union{IndexSet,Nothing}=nothing,
                      name::Union{AbstractString,Nothing}=nothing)
    E = TensorExpression(X)
    isZeroTens(E) && return E
    free = free_indices_ordered(E)
    kp, kq = findfirst(r -> r[1] == p, free), findfirst(r -> r[1] == q, free)
    (kp === nothing || kq === nothing || p == q) &&
        throw(ArgumentError("fierz_expand: p and q must be two free indices of the expression"))
    lp, lq = free[kp][2], free[kq][2]
    S = p.index_set
    q.index_set === S || throw(ArgumentError("fierz_expand: p and q must be indices of one spinor set"))
    # representation
    rep, nm = _rep_of(TensorExpression(E), symmetric, orientation, sign)
    rep === nothing && (nm = "Γ")
    rep === nothing && vectors !== nothing && (rep = clifford_representation(vectors, S; symmetric, orientation, sign))
    rep === nothing && throw(ArgumentError("fierz_expand: no Clifford algebra of a dimension that is a number: X holds no " *
                                           "gamma of one, and `vectors` gives none on the set of p"))
    rep.S === S || throw(ArgumentError("fierz_expand: p and q are not of the spinor set of X's gammas"))
    name === nothing || (nm = String(name))
    d = rep.V.range
    top = isodd(d) ? (d - 1) ÷ 2 : d
    ks = ranks === nothing ? (0:top) : ranks
    all(k -> 0 <= k <= top, ks) || throw(ArgumentError("fierz_expand: the ranks of the basis are 0 to $top here " *
                                                       "(in an odd dimension the higher ones are dual to these)"))
    conv = (symmetric=rep.s1, orientation=rep.orientation, sign=rep.sign)
    # rename p, q in X
    claimed = IndexTypes[]
    collect_indices!(claimed, E)
    fresh(set) = (x = _fresh_index(set, claimed); push!(claimed, x); x)
    p2, q2 = fresh(S), fresh(S)
    Xr = copy(E)
    set_indices_deep!(Xr, Dict{IndexPair,IndexPair}((p => lp) => (p2 => lp), (q => lq) => (q2 => lq)))
    cs = [fresh(rep.V) for _ in 1:maximum(ks; init=0)]
    out = CoeffPair[]
    for k in ks
        dual = _fierz_element(nm, [c => lower for c in cs[1:k]], q2 => op_pos(lq), p2 => op_pos(lp), rep)
        c = simplify(reduce_clifford(dual * Xr; conv...))
        isZeroTens(c) && continue
        # free a dummy named p or q
        c = rename_dummies_excluded!(copy(TensorExpression(c)), [p, q])
        element = _fierz_element(nm, [x => upper for x in cs[1:k]], p => lp, q => lq, rep)
        append!(out, summands(TensorExpression(_fierz_norm(rep, nm, k, lp, lq) * element * c)))
    end
    return isempty(out) ? zero() : simplify(TensorExpression(out))
end

# basis element on (s1, s2)
_fierz_element(nm, vs, s1, s2, rep) =
    !isempty(vs) ? _gamma_element(nm, vs, s1, s2, rep) : s1[2] != s2[2] ? KroneckerDelta([s1, s2]) : generate_metric(s1, s2)

# cached norms
const _FIERZ_NORMS = Dict{Any,Any}()
# 1/(k! n), n the element's self-contraction
function _fierz_norm(rep, nm, k, lp, lq)
    key = (rep.V.name, rep.S.name, rep.s1, rep.orientation, rep.sign, k, lp, lq)
    return _memo(_FIERZ_NORMS, key) do
        cl = IndexTypes[]
        fresh(set) = (x = _fresh_index(set, cl); push!(cl, x); x)
        cs = [fresh(rep.V) for _ in 1:k]
        u, v = fresh(rep.S), fresh(rep.S)
        full = simplify(reduce_clifford(_fierz_element(nm, [c => upper for c in cs], u => lp, v => lq, rep) *
                                        _fierz_element(nm, [c => lower for c in cs], v => op_pos(lq), u => op_pos(lp), rep);
                                        symmetric=rep.s1, orientation=rep.orientation, sign=rep.sign))
        S = summands(TensorExpression(full))
        (length(S) == 1 && isempty(terms(S[1][2]))) ||
            error("fierz_expand: the element of rank $k contracted with itself is not a number: $full")
        binomial(rep.V.range, k) // S[1][1]
    end
end

# (representation, name) of the first gamma
function _rep_of(ts, symmetric, orientation::Int, sign::Int)
    k = findfirst(t -> t isa GammaTensorSuperType, ts)
    k === nothing && return (nothing, "")
    V, S = _gamma_sets(ts[k])
    (V === nothing || S === nothing) && return (nothing, "")
    sym = symmetric === nothing ? _declared_symmetry(ts) : symmetric
    return (clifford_representation(V, S; symmetric=sym, orientation, sign), name(ts[k]))
end
# of E's first term with one
function _rep_of(E::TensorExpression, symmetric, orientation::Int, sign::Int)
    for (_, tt) in summands(E)
        r = _rep_of(terms(tt), symmetric, orientation, sign)
        r[1] === nothing || return r
    end
    return (nothing, "")
end

# steps until none is left: (summands, changed), nothing over `budget`
function _reduce_steps(c, start::TensorTerm, rep, nm, fierz::Bool, basis::Bool; rank=nothing, budget::Int=typemax(Int))
    out = CoeffPair[]
    changed = false
    live = Tuple{CoeffPair,Bool}[(CoeffPair(c, start), basis)]
    rounds = 0
    while !isempty(live)
        (rounds += 1) > 10_000 && error("reduce_clifford: no end in sight after 10000 rounds")
        stepped, based = CoeffPair[], CoeffPair[]
        for ((c1, t1), eligible) in live
            if eligible
                B, whole = _pieces_in_basis(terms(t1), rep, nm, fierz)
                if B !== nothing
                    changed = true
                    for (c2, t2) in summands(TensorExpression(c1 * B))
                        isZero(c2) || push!(fierz && whole ? out : based, CoeffPair(c2, t2))
                    end
                    continue
                end
            end
            r = _clifford_step(t1, rep)
            fierz && r === nothing && (r = _fierz_step(t1, rep, nm, rank))
            if r === nothing
                # rank-0 gammas back to deltas and forms
                fs = terms(t1)
                any(t -> t isa GammaTensorSuperType && isempty(_vslots(t)), fs) || (push!(out, CoeffPair(c1, t1)); continue)
                back = prod((t isa GammaTensorSuperType && isempty(_vslots(t)) ? _from_rank0(t, rep) : t for t in fs); init=1)
                append!(out, summands(TensorExpression(c1 * back)))
                continue
            end
            changed = true
            for (c2, t2) in r
                isZero(c2) || push!(stepped, CoeffPair(c1 * c2, t2))
            end
            # merge within a round too
            if length(stepped) ÷ 4 > budget
                m = collect_terms(TensorExpression(stepped))
                stepped = isZeroTens(m) ? CoeffPair[] : collect(summands(m))
                length(stepped) > budget && return nothing, changed
            end
        end
        if length(stepped) > 64
            m = !fierz ? simplify(TensorExpression(stepped)) : rank === nothing ? TensorExpression(stepped) : collect_terms(TensorExpression(stepped))
            stepped = isZeroTens(m) ? CoeffPair[] : collect(summands(m))
        end
        length(stepped) > budget && return nothing, changed
        live = vcat(Tuple{CoeffPair,Bool}[(q, basis) for q in stepped], Tuple{CoeffPair,Bool}[(q, false) for q in based])
    end
    return out, changed
end
