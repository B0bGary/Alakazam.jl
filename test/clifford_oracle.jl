##############################################################################################
# exact matrix evaluation of Clifford expressions, the check on reduce_clifford's identities;
# include after `using Alakazam`. Gammas are Jordan-Wigner's in a CliffordRep's conventions, the
# charge conjugation solved for
##############################################################################################

const _CQ = Complex{Rational{Int}}

# exact matrix helpers: the sizes here are a few dozen at most
function _matmul(A::AbstractMatrix, B::AbstractMatrix)
    m, s = size(A)
    n = size(B, 2)
    C = zeros(_CQ, m, n)
    for j in 1:n, k in 1:s
        b = B[k, j]
        iszero(b) && continue
        for i in 1:m
            a = A[i, k]
            iszero(a) || (C[i, j] += a * b)
        end
    end
    return C
end
function _kron(A::AbstractMatrix, B::AbstractMatrix)
    (ma, na), (mb, nb) = size(A), size(B)
    C = zeros(_CQ, ma * mb, na * nb)
    for i in 1:ma, j in 1:na, k in 1:mb, l in 1:nb
        C[(i - 1) * mb + k, (j - 1) * nb + l] = A[i, j] * B[k, l]
    end
    return C
end
_identity(N) = _CQ[i == j ? 1 : 0 for i in 1:N, j in 1:N]
_symmetry(M) = M == permutedims(M) ? 1 : M == -permutedims(M) ? -1 : 0

# a basis of the null space of A, by exact Gauss-Jordan elimination
function _nullspace_exact(A::Base.Matrix{_CQ})
    A = copy(A)
    m, n = size(A)
    piv, r = Int[], 0
    for c in 1:n
        p = findfirst(i -> !iszero(A[i, c]), (r + 1):m)
        p === nothing && continue
        p += r
        r += 1
        A[[r, p], :] = A[[p, r], :]
        A[r, :] ./= A[r, c]
        for i in 1:m
            i != r && !iszero(A[i, c]) && (A[i, :] .-= A[i, c] .* A[r, :])
        end
        push!(piv, c)
        r == m && break
    end
    out = Vector{_CQ}[]
    for f in setdiff(1:n, piv)
        v = zeros(_CQ, n)
        v[f] = 1
        for (k, c) in enumerate(piv)
            v[c] = -A[k, f]
        end
        push!(out, v)
    end
    return out
end
# the inverse of an invertible matrix, column by column
function _inverse_exact(A::Base.Matrix{_CQ})
    N = size(A, 1)
    X = zeros(_CQ, N, N)
    for j in 1:N
        v = only(_nullspace_exact(hcat(A, -_CQ[i == j ? 1 : 0 for i in 1:N])))
        X[:, j] = v[1:N] ./ v[end]
    end
    return X
end

# n anticommuting Hermitian matrices squaring to one, of size 2^(n÷2): Jordan-Wigner
function _euclidean_gammas(n::Int)
    σ1, σ2, σ3, id = _CQ[0 1; 1 0], _CQ[0 -im; im 0], _CQ[1 0; 0 -1], _CQ[1 0; 0 1]
    m = n ÷ 2
    m == 0 && return [fill(_CQ(1), 1, 1)]
    gs = Base.Matrix{_CQ}[]
    for j in 1:m
        pre, post = fill(σ3, j - 1), fill(id, m - j)
        push!(gs, foldl(_kron, vcat(pre, [σ1], post)))
        push!(gs, foldl(_kron, vcat(pre, [σ2], post)))
    end
    isodd(n) && push!(gs, _CQ(im)^m * foldl(_matmul, gs))
    return gs
end
# gammas in the conventions given; a direction squaring to -1 gets an i
function _oracle_gammas(d, neg, sign, orientation)
    gs = _euclidean_gammas(d)
    gs = [(k <= neg) == (sign == 1) ? _CQ(im) * gs[k] : gs[k] for k in 1:d]
    isodd(d) && (gs[end] = orientation * gs[end])
    return gs
end

# K with K^T = s0 K and (γ^a K)^T = s1 γ^a K, or nothing; slow for large N
function _charge_conjugation(gs, s0::Int, s1::Int)
    N = size(gs[1], 1)
    at(i, j) = (j - 1) * N + i
    rows = Vector{_CQ}[]
    for i in 1:N, j in 1:N
        r = zeros(_CQ, N^2)
        r[at(i, j)] += 1
        r[at(j, i)] -= s0
        push!(rows, r)
    end
    for g in gs, i in 1:N, j in 1:N
        r = zeros(_CQ, N^2)
        for k in 1:N
            r[at(k, j)] += g[i, k]
            r[at(k, i)] -= s1 * g[j, k]
        end
        push!(rows, r)
    end
    ns = _nullspace_exact(permutedims(reduce(hcat, rows)))
    return isempty(ns) ? nothing : reshape(ns[1], N, N)
end
# the same as a product of the symmetric gammas, or of the antisymmetric ones
function _product_conjugation(gs, s0::Int, s1::Int)
    N = size(gs[1], 1)
    any(g -> _symmetry(g) == 0, gs) && return nothing
    for C in (foldl(_matmul, filter(g -> _symmetry(g) == 1, gs); init=_identity(N)),
              foldl(_matmul, filter(g -> _symmetry(g) == -1, gs); init=_identity(N)))
        _symmetry(C) == s0 && all(g -> _symmetry(_matmul(g, C)) == s1, gs) && return C
    end
    return nothing
end

# a CliffordRep's matrices: gammas (row lowered, column raised), η, ε_{αβ} (K), ε^{αβ} (U)
struct OracleRep
    V::IndexSet
    S::IndexSet
    γ::Vector{Base.Matrix{_CQ}}
    η::Vector{Int}
    K::Base.Matrix{_CQ}
    U::Base.Matrix{_CQ}
    raise::Int
    lowerc::Int
end
function oracle(rep)
    d, neg = rep.V.range, rep.V.signature[1]
    gs = _oracle_gammas(d, neg, rep.sign, rep.orientation)
    K = _product_conjugation(gs, Alakazam._pair_flip_sign(rep.S), rep.s1)
    c, _ = Alakazam._form_conventions(rep.S)
    return OracleRep(rep.V, rep.S, gs, rep.η, K, c * _inverse_exact(K), rep.raise, rep.lowerc)
end

# antisymmetrised γ^{a1}⋯γ^{ak} at index values a (1-based)
function _gamma_product(rep::OracleRep, a)
    N = size(rep.K, 1)
    allunique(a) || return zeros(_CQ, N, N)
    M = _identity(N)
    for x in a
        M = _matmul(M, rep.γ[x])
    end
    return M
end

# components for a non-Clifford tensor: small integers seeded by its name, with its symmetry
function _component_array(t, rep::OracleRep, tables)
    get!(tables, Alakazam.name(t)) do
        dims = Tuple(p[1].index_set === rep.S ? size(rep.K, 1) : rep.V.range for p in Alakazam.indices(t))
        s = hash(Alakazam.name(t))
        A = zeros(_CQ, dims)
        for I in CartesianIndices(A)
            s = s * 0x5851f42d4c957f2d + 0x14057b7ef767814f
            A[I] = Int((s >> 33) % 7) - 3
        end
        for tab in Alakazam.tableaux(t)
            all(==(1), tab.row_lengths) || continue
            col = tab.index_assignment
            B = zeros(_CQ, dims)
            for q in Alakazam.permutations(eachindex(col))
                perm = collect(1:length(dims))
                perm[col] = col[q]
                B .+= Alakazam.permutation_sign(q) .* permutedims(A, perm)
            end
            A = B
        end
        A
    end
end

# one factor's array over its slots, at the levels written
function _factor_array(t, rep::OracleRep, tables=Dict{String,Array{_CQ}}())
    Alakazam._clifford_member(t, rep) || return _component_array(t, rep, tables)
    inds = Alakazam.indices(t)
    d, N = rep.V.range, size(rep.K, 1)
    spin(p) = p[1].index_set === rep.S
    dims = Tuple(spin(p) ? N : d for p in inds)
    A = zeros(_CQ, dims)
    if t isa Alakazam.GammaTensorSuperType
        vs = [k for k in eachindex(inds) if !spin(inds[k])]
        r, c = [k for k in eachindex(inds) if spin(inds[k])]
        for vals in Iterators.product((1:d for _ in vs)...)
            M = _gamma_product(rep, collect(vals))
            # lowered vector slots take η, a raised row ε^{αβ}, a lowered column ε_{βγ}
            f = prod((inds[vs[k]][2] == lower ? rep.η[vals[k]] : 1 for k in eachindex(vs)); init=1)
            inds[r][2] == upper && (M = rep.raise * _matmul(rep.U, M))
            inds[c][2] == lower && (M = rep.lowerc * _matmul(M, permutedims(rep.K)))
            for α in 1:N, β in 1:N
                iszero(M[α, β]) && continue
                idx = Vector{Int}(undef, length(inds))
                for (k, v) in zip(vs, vals)
                    idx[k] = v
                end
                idx[r], idx[c] = α, β
                A[idx...] = f * M[α, β]
            end
        end
    elseif t isa Alakazam.KroneckerSuperType
        for x in 1:dims[1]
            A[x, x] = 1
        end
    elseif length(inds) == 2 && spin(inds[1])
        A .= inds[1][2] == lower ? rep.K : rep.U
    elseif length(inds) == 2
        for x in 1:d
            A[x, x] = rep.η[x]
        end
    else                                     #a Levi-Civita tensor, ε^{0…d-1} = 1
        for p in Alakazam.permutations(1:d)
            s = Alakazam.permutation_sign(p)
            for k in eachindex(inds)
                inds[k][2] == lower && (s *= rep.η[p[k]])
            end
            A[p...] = s
        end
    end
    return A
end

# a network of factors contracted, over the labels `free` in order
function _contract_network(arrays::Vector, labels::Vector{Vector{UInt64}}, free::Vector{UInt64})
    isempty(arrays) && return fill(one(_CQ), ())
    # a label met twice on one factor is a trace, taken on that factor first
    for k in eachindex(arrays)
        while true
            L = labels[k]
            j = findfirst(x -> count(==(x), L) == 2, L)
            j === nothing && break
            j2 = findnext(==(L[j]), L, j + 1)
            A = arrays[k]
            keep = [x for x in eachindex(L) if x != j && x != j2]
            B = zeros(_CQ, Tuple(size(A, x) for x in keep))
            for I in CartesianIndices(A)
                I[j] == I[j2] || continue
                B[Tuple(I[x] for x in keep)...] += A[I]
            end
            arrays[k], labels[k] = B, L[keep]
        end
    end
    # greedy: next the factor sharing most labels
    left = collect(eachindex(arrays))
    first_k = argmin(k -> length(arrays[k]), left)
    acc, accl = arrays[first_k], labels[first_k]
    deleteat!(left, findfirst(==(first_k), left))
    while !isempty(left)
        j = argmax(k -> (count(in(accl), labels[k]), -length(arrays[k])), left)
        deleteat!(left, findfirst(==(j), left))
        B, Bl = arrays[j], labels[j]
        shared = [x for x in accl if x in Bl]
        ra = [x for x in accl if !(x in shared)]
        rb = [x for x in Bl if !(x in shared)]
        pa = vcat([findfirst(==(x), accl) for x in ra], [findfirst(==(x), accl) for x in shared])
        pb = vcat([findfirst(==(x), Bl) for x in shared], [findfirst(==(x), Bl) for x in rb])
        Ap = permutedims(acc, pa)
        Bp = permutedims(B, pb)
        sa = size(Ap)[1:length(ra)]
        sb = size(Bp)[(length(shared) + 1):end]
        m = prod(sa; init=1)
        s = prod(size(Ap)[(length(ra) + 1):end]; init=1)
        n = prod(sb; init=1)
        C = reshape(_matmul(reshape(Ap, m, s), reshape(Bp, s, n)), (sa..., sb...))
        acc, accl = C, vcat(ra, rb)
    end
    isempty(free) && return fill(acc[], ())
    return permutedims(acc, [findfirst(==(x), accl) for x in free])
end

_evaluate(factors, rep::OracleRep, free, tables=Dict{String,Array{_CQ}}()) =
    _contract_network(Any[_factor_array(t, rep, tables) for t in factors],
                      Vector{UInt64}[UInt64[p[1].uid for p in Alakazam.indices(t)] for t in factors], free)

# an expression's value over its free pairs, nothing for zero; `tables` keeps components by name
function oracle_value(E, rep::OracleRep, free, tables=Dict{String,Array{_CQ}}())
    labels = UInt64[p[1].uid for p in free]
    acc = nothing
    for (c, tt) in summands(TensorExpression(E))
        Alakazam.isZero(c) && continue
        A = _CQ(c) .* _evaluate(collect(Alakazam.terms(tt)), rep, labels, tables)
        acc = acc === nothing ? A : acc .+ A
    end
    return acc
end
# whether R has the value of P, a single term whose free indices both have
function same_value(P, R, rep::OracleRep)
    free = Alakazam._free_slots(collect(Alakazam.terms(only(summands(TensorExpression(P)))[2])))
    tables = Dict{String,Array{_CQ}}()
    vP, vR = oracle_value(P, rep, free, tables), oracle_value(R, rep, free, tables)
    vP === nothing && return vR === nothing || all(iszero, vR)
    vR === nothing && return all(iszero, vP)
    return vP == vR
end

##############################################################################################
# components of any expression, the check on invariant_form: every set with its metric, fermions
# Grassmann. A term with k fermions is summed over the k! ways of giving them k assignments of
# components, with sign
##############################################################################################

# a set's metric: ε_{ab} (K), ε^{ab} (U), and the signs in X^a = raise ε^{ab}X_b,
# X_a = lowerc ε_{ab}X^b
function _set_metric(S, rep::OracleRep)
    S === rep.S && return (rep.K, rep.U, rep.raise, rep.lowerc)
    n = S.range
    # no metric: nothing joins the levels, both take the field's components
    S.metric_type === nothing && return (_identity(n), _identity(n), 1, 1)
    if S.metric_type <: Alakazam.SymMetricSuperType
        η = _CQ[i == j ? (i <= S.signature[1] ? -1 : 1) : 0 for i in 1:n, j in 1:n]
        return (η, η, 1, 1)
    end
    K = zeros(_CQ, n, n)
    for x in 1:2:n
        K[x, x + 1], K[x + 1, x] = 1, -1
    end
    c, s = Alakazam._form_conventions(S)
    return (K, c * _inverse_exact(K), s, s * c)
end

# M applied on slot k: A'[…, i, …] = Σ_j M[i, j] A[…, j, …]
function _on_slot(A, M, k)
    n = ndims(A)
    perm = vcat(k, [x for x in 1:n if x != k])
    B = permutedims(A, perm)
    sz = size(B)
    B = reshape(_matmul(M, reshape(B, sz[1], :)), sz)
    return permutedims(B, invperm(perm))
end

# a non-Clifford tensor's components: seeded at default levels, tableaux applied, traces taken out
# if traceless, then slots raised or lowered
function _field_array(t, rep::OracleRep, tables, a, traceless)
    inds = Alakazam.indices(t)
    base = get!(tables, (Alakazam.name(t), a)) do
        dims = Tuple(p[1].index_set.range for p in inds)
        s = hash((Alakazam.name(t), a))
        A = zeros(_CQ, dims)
        for I in CartesianIndices(A)
            s = s * 0x5851f42d4c957f2d + 0x14057b7ef767814f
            A[I] = Int((s >> 33) % 7) - 3
        end
        for tab in Alakazam.tableaux(t)
            rows = Alakazam.build_rows(tab.index_assignment, tab.row_lengths)
            cols = [[r[c] for r in rows if c <= length(r)] for c in 1:maximum(length.(rows))]
            for (lines, signed) in ((rows, false), (cols, true)), l in lines
                length(l) > 1 || continue
                B = zeros(_CQ, dims)
                for q in Alakazam.permutations(eachindex(l))
                    perm = collect(1:length(dims))
                    perm[l] = l[q]
                    B .+= (signed ? Alakazam.permutation_sign(q) : 1) .* permutedims(A, perm)
                end
                A = B
            end
        end
        if Alakazam.name(t) in traceless
            # take out traces, X - tr(X) g/tr(g g) on each pair of one set, until none is left
            for _ in 1:length(inds), x in eachindex(inds), y in (x + 1):length(inds)
                S = inds[x][1].index_set
                inds[y][1].index_set === S || continue
                K, U, _, _ = _set_metric(S, rep)
                g = S.default_position == lower ? U : K                   #contracts two slots at the default level
                h = S.default_position == lower ? K : U
                keep = [z for z in eachindex(inds) if z != x && z != y]
                tr = zeros(_CQ, Tuple(size(A, z) for z in keep))
                for I in CartesianIndices(A)
                    tr[(I[z] for z in keep)...] += g[I[x], I[y]] * A[I]
                end
                gg = sum(g[u, v] * h[u, v] for u in axes(g, 1), v in axes(g, 2))
                for I in CartesianIndices(A)
                    A[I] -= tr[(I[z] for z in keep)...] * h[I[x], I[y]] / gg
                end
            end
        end
        A
    end
    A = base
    for (k, p) in enumerate(inds)
        S = p[1].index_set
        p[2] == S.default_position && continue
        K, U, raise, lowerc = _set_metric(S, rep)
        A = _on_slot(A, p[2] == upper ? raise .* U : lowerc .* K, k)
    end
    return A
end

# any factor's components at its levels
function _any_array(t, rep::OracleRep, tables, a, traceless)
    Alakazam._clifford_member(t, rep) && return _factor_array(t, rep)
    inds = Alakazam.indices(t)
    if (t isa Alakazam.MetricSuperType || t isa Alakazam.KroneckerSuperType) && length(inds) == 2
        S = inds[1][1].index_set
        t isa Alakazam.KroneckerSuperType && return _identity(S.range)
        K, U, _, _ = _set_metric(S, rep)
        inds[1][2] == inds[2][2] || error("oracle: a metric at two levels")
        return inds[1][2] == lower ? K : U
    end
    return _field_array(t, rep, tables, a, traceless)
end

# E's value with Grassmann fermions: fermion number => sum of those terms, zeros left out
function grassmann_value(E, rep::OracleRep, free; traceless=(), tables=Dict{Any,Array{_CQ}}())
    labels = UInt64[p[1].uid for p in free]
    out = Dict{Int,Any}()
    for (c, tt) in summands(TensorExpression(E))
        Alakazam.isZero(c) && continue
        fs = collect(Alakazam.terms(tt))
        odd = [k for k in eachindex(fs) if isodd(Alakazam.grading(fs[k])) && !Alakazam._clifford_member(fs[k], rep)]
        kf = length(odd)
        acc = nothing
        for σ in Alakazam.permutations(1:kf)
            asg = zeros(Int, length(fs))
            for (j, k) in enumerate(odd)
                asg[k] = σ[j]
            end
            arrays = Any[_any_array(fs[k], rep, tables, asg[k], traceless) for k in eachindex(fs)]
            ls = Vector{UInt64}[UInt64[p[1].uid for p in Alakazam.indices(f)] for f in fs]
            A = (Alakazam.permutation_sign(σ) * _CQ(c)) .* _contract_network(arrays, ls, labels)
            acc = acc === nothing ? A : acc .+ A
        end
        out[kf] = haskey(out, kf) ? out[kf] .+ acc : acc
    end
    return Dict(k => v for (k, v) in out if !all(iszero, v))
end
