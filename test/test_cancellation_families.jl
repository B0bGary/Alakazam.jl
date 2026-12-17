# terms that must and must not cancel, checked against their values
#
# random components obey each factor's symmetries, grading (odd ones Grassmann) and form. From a
# random T the generator writes T' = sT another way and a T'' that differs: simplify, hard_simplify,
# collect_terms and drop_zeros must keep the value, and T - T'' must stay when it is not zero.
# A missed cancellation of T - sT' is counted, not failed
#    FAM_CASES=2000 FAM_SEED=7 FAM_VERBOSE=1 julia --project=. test/runtests.jl

module _CancellationFamilies
using Alakazam, Test
const AK = Alakazam

# user forms: FamFormC lowers through its first slot, ε_{ab}F^a = F_b; FamFormG is Gates',
# ψ_α = ψ^β C_{βα}, ψ^α = C^{αβ}ψ_β
mutable struct FamFormC <: AntisymMetricSuperType
    data::AK.TensorData
    indices::Vector{AK.IndexPair}
end
mutable struct FamFormG <: AntisymMetricSuperType
    data::AK.TensorData
    indices::Vector{AK.IndexPair}
end
Alakazam.antisym_contraction(::FamFormC, slot::Integer) = slot == 1 ? 1 : -1
Alakazam.antisym_contraction(g::FamFormG, slot::Integer) =
    AK.indices(g)[1][2] == lower ? (slot == 1 ? 1 : -1) : (slot == 2 ? 1 : -1)

# ----------------------------------------------------------------- seeded rng and small matrices
mutable struct Rng; s::UInt64; end
next!(r::Rng) = (x = r.s; x ⊻= x << 13; x ⊻= x >> 7; x ⊻= x << 17; r.s = x)
unif(r::Rng) = (next!(r) >> 11) * 2.0^-53
pick(r::Rng, v) = v[Int(next!(r) % UInt64(length(v))) + 1]
coin(r::Rng, p=0.5) = unif(r) < p
function shuffled(r::Rng, v)
    w = collect(v)
    for i in length(w):-1:2
        j = Int(next!(r) % UInt64(i)) + 1
        w[i], w[j] = w[j], w[i]
    end
    return w
end
function minv(M::Matrix{Float64})
    n = size(M, 1)
    n == 2 && return [M[2,2] -M[1,2]; -M[2,1] M[1,1]] ./ (M[1,1] * M[2,2] - M[1,2] * M[2,1])
    n == 3 || error("only 2 and 3 dimensions are modelled")
    C = [(-1)^(i + j) * mdet(M[setdiff(1:3, i), setdiff(1:3, j)]) for i in 1:3, j in 1:3]
    return permutedims(C) ./ mdet(M)
end
mdet(M::Matrix{Float64}) = size(M, 1) == 2 ? M[1,1] * M[2,2] - M[1,2] * M[2,1] :
    sum(M[1, j] * (-1)^(1 + j) * mdet(M[2:3, setdiff(1:3, j)]) for j in 1:3)

# ----------------------------------------------------------------- Grassmann numbers
const GN = Dict{UInt128,Float64}
gnum(x::Real) = iszero(x) ? GN() : GN(UInt128(0) => Float64(x))
function gadd!(a::GN, b::GN, s::Real=1)
    for (k, v) in b
        a[k] = get(a, k, 0.0) + s * v
    end
    return a
end
function gmul(a::GN, b::GN)
    out = GN()
    for (ka, va) in a, (kb, vb) in b
        (ka & kb) != 0 && continue
        s = 0
        x = kb
        while x != 0
            j = trailing_zeros(x)
            x &= x - 1
            s += count_ones(ka >> (j + 1))
        end
        out[ka | kb] = get(out, ka | kb, 0.0) + (isodd(s) ? -1.0 : 1.0) * va * vb
    end
    return out
end
function gclose(a::GN, b::GN; rtol=1e-8)
    scale = maximum(abs, values(a); init=1.0)
    scale = max(scale, maximum(abs, values(b); init=1.0))
    return all(k -> abs(get(a, k, 0.0) - get(b, k, 0.0)) <= rtol * scale, union(keys(a), keys(b)))
end
allclose(a, b) = length(a) == length(b) && all(gclose(x, y) for (x, y) in zip(a, b))
allzero(a) = all(x -> gclose(x, GN()), a)

# ----------------------------------------------------------------- the model
mutable struct Model
    rng::Rng
    G::Dict{String,Matrix{Float64}}        #the lowered form of each set
    H::Dict{String,Matrix{Float64}}        #the raised form, determined by the lowered one
    conv::Dict{String,Tuple{Int,Int}}      #the slots of the form that lowering and raising contract through
    store::Dict{Any,GN}
    ngen::Int
end
lowmat(m::Model, S) = m.conv[S.name][1] == 1 ? permutedims(m.G[S.name]) : m.G[S.name]     #X_a = L_{ab}X^b
raisemat(m::Model, S) = minv(lowmat(m, S))                                                #X^a = R^{ab}X_b
function Model(seed, sets)
    m = Model(Rng(seed), Dict(), Dict(), Dict(), Dict(), 0)
    for S in sets
        n = S.range
        if S.metric_type <: AK.SymMetricSuperType
            # A D A' keeps D's signature, its first S.signature[1] directions negative
            A = [Float64(i == j) + 0.4 * (2unif(m.rng) - 1) for i in 1:n, j in 1:n]
            D = [i == j ? (i <= S.signature[1] ? -1.0 : 1.0) * (0.5 + unif(m.rng)) : 0.0 for i in 1:n, j in 1:n]
            G = A * D * permutedims(A)
            m.G[S.name] = (G + permutedims(G)) / 2
            m.conv[S.name] = (2, 2)
        else
            c = 0.5 + 1.5unif(m.rng)
            m.G[S.name] = [0.0 c; -c 0.0]
            m.conv[S.name] = S.metric_type === FamFormC ? (1, 1) : S.metric_type === FamFormG ? (1, 2) : (2, 2)
        end
        R = raisemat(m, S)
        m.H[S.name] = m.conv[S.name][2] == 2 ? R : permutedims(R)
    end
    return m
end
newgen!(m::Model) = (m.ngen += 1; m.ngen <= 127 || error("out of Grassmann generators"); UInt128(1) << m.ngen)
function fieldcomp(m::Model, key, comps::Tuple, ds::Tuple, odd::Bool, symm::Int)
    sg = 1
    if symm != 0 && length(comps) == 2
        comps[1] == comps[2] && symm == -1 && return GN()
        comps[1] > comps[2] && (comps = (comps[2], comps[1]); sg = symm)
    end
    v = get!(m.store, (key, comps, ds)) do
        x = (0.3 + unif(m.rng)) * (coin(m.rng) ? 1 : -1)
        odd ? GN(newgen!(m) => x) : gnum(x)
    end
    return sg == 1 ? v : GN(k => -x for (k, x) in v)
end

"""The derivative slots, outermost first, and the field inside a chain of partial derivatives."""
function flatten(t)
    ds = AK.IndexPair[]
    while t isa AK.OperatorSuperType
        append!(ds, AK.op_indices(t))
        O = AK.operand(t)
        (AK.singleterm(O) && isone(AK.first_coef(O)) && length(AK.terms(AK.first_summand(O))) == 1) ||
            error("a derivative of more than one factor is not modelled: $t")
        t = AK.terms(AK.first_summand(O))[1]
    end
    return ds, t
end
slots_of(t) = t isa AK.OperatorSuperType ? (f = flatten(t); vcat(f[1], AK.indices(f[2]))) : AK.indices(t)
"""The operators of a chain, outermost first, when one is not a partial: such a chain does not commute."""
function chainops(t)
    ops = AK.OperatorSuperType[]
    while t isa AK.OperatorSuperType
        push!(ops, t)
        t = AK.terms(AK.first_summand(AK.operand(t)))[1]
    end
    return all(o -> o isa AK.PartialDerivative, ops) ? nothing : ops
end
"""Each derivative's components of `d`, in the order its own symmetry puts them, and the sign that takes."""
function opcomps(ops, d)
    sg, out, k = 1, Tuple[], 0
    for o in ops
        n = length(AK.op_indices(o))
        c = d[(k + 1):(k + n)]
        k += n
        tabs = AK.tableaux(o)
        if n == 2 && length(tabs) == 1
            rl = first(tabs).row_lengths
            kd = rl == [2] ? 1 : rl == [1, 1] ? -1 : 0
            kd == -1 && c[1] == c[2] && return 0, ()
            kd != 0 && c[1] > c[2] && (c = [c[2], c[1]]; sg *= kd)
        end
        push!(out, Tuple(c))
    end
    return sg, Tuple(out)
end
islevicivita(t) = t isa AK.EpsilonTensor && AK.indices(t)[1][1].index_set.metric_type <: AK.SymMetricSuperType
function levicivita(p)
    s = 1
    p = copy(p)
    for i in eachindex(p)
        while p[i] != i
            j = p[i]; p[i], p[j] = p[j], p[i]; s = -s
        end
    end
    return s
end

function factorval(m::Model, t, vals::Vector{Int})
    if t isa AK.KroneckerSuperType
        return gnum(vals[1] == vals[2] ? 1 : 0)
    end
    if t isa AK.MetricSuperType && length(AK.indices(t)) == 2 && !islevicivita(t)
        S = AK.indices(t)[1][1].index_set
        (pa, pb) = (AK.indices(t)[1][2], AK.indices(t)[2][2])
        a, b = vals
        pa == lower && pb == lower && return gnum(m.G[S.name][a, b])
        pa == upper && pb == upper && return gnum(m.H[S.name][a, b])
        L = lowmat(m, S); Hm = m.H[S.name]                     #mixed levels: the raised form with a slot lowered
        pa == lower && return gnum(sum(L[a, c] * Hm[c, b] for c in 1:S.range))
        return gnum(sum(L[b, c] * Hm[a, c] for c in 1:S.range))
    end
    ds, leaf = flatten(t)
    nd = length(ds)
    inds = AK.indices(leaf)
    dr = [pos == lower ? [(vals[k], 1.0)] : (R = raisemat(m, i.index_set); [(b, R[vals[k], b]) for b in 1:i.index_set.range])
          for (k, (i, pos)) in enumerate(ds)]
    lr = [pos == upper ? [(vals[nd+k], 1.0)] : (L = lowmat(m, i.index_set); [(b, L[vals[nd+k], b]) for b in 1:i.index_set.range])
          for (k, (i, pos)) in enumerate(inds)]
    # an odd derivative makes it odd; a chain with one other than ∂ is keyed by their names
    odd = isodd(AK.grading(t))
    symm = AK.isSymmetric(leaf) ? 1 : AK.isAntisymmetric(leaf) ? -1 : 0
    ops = chainops(t)
    key = ops === nothing ? (typeof(leaf), AK.name(leaf), length(inds), symm, odd) :
          (typeof(leaf), AK.name(leaf), length(inds), symm, odd, Tuple(AK.name(o) for o in ops))
    out = GN()
    for dc in Iterators.product(dr...), lc in Iterators.product(lr...)
        w = prod(x[2] for x in dc; init=1.0) * prod(x[2] for x in lc; init=1.0)
        iszero(w) && continue
        comps = Tuple(x[1] for x in lc)
        if islevicivita(leaf)
            allunique(comps) || continue
            gadd!(out, gnum(levicivita(collect(comps)) / sqrt(abs(mdet(m.G[inds[1][1].index_set.name])))), w)
        elseif ops === nothing
            gadd!(out, fieldcomp(m, key, comps, Tuple(sort([x[1] for x in dc])), odd, symm), w)
        else
            sg, dk = opcomps(ops, [x[1] for x in dc])
            sg == 0 || gadd!(out, fieldcomp(m, key, comps, dk, odd, symm), sg * w)
        end
    end
    return out
end
function termval(m::Model, tt, assign::Dict{UInt64,Int})
    fs = AK.terms(tt)
    sl = [slots_of(f) for f in fs]
    cnt = Dict{UInt64,Int}(); rng = Dict{UInt64,Int}()
    for s in sl, (i, _) in s
        cnt[i.uid] = get(cnt, i.uid, 0) + 1
        rng[i.uid] = i.index_set.range
    end
    dums = [u for (u, c) in cnt if c == 2 && !haskey(assign, u)]
    out = GN(); a = copy(assign)
    for vals in Iterators.product((1:rng[u] for u in dums)...)
        for (u, v) in zip(dums, vals); a[u] = v; end
        x = gnum(1)
        for (f, s) in zip(fs, sl)
            x = gmul(x, factorval(m, f, [a[i.uid] for (i, _) in s]))
            isempty(x) && break
        end
        gadd!(out, x)
    end
    return out
end
function values_at(m::Model, E, free)
    E = TensorExpression(E)
    out = GN[]
    for vals in Iterators.product((1:i.index_set.range for i in free)...)
        assign = Dict{UInt64,Int}(i.uid => v for (i, v) in zip(free, vals))
        v = GN()
        for (c, tt) in AK.summands(E)
            c = AK._unwrapnum(c)
            c isa Real || error("a coefficient $c is not modelled")
            AK.isZero(c) && continue
            isempty(AK.terms(tt)) ? gadd!(v, gnum(c)) : gadd!(v, termval(m, tt, assign), c)
        end
        push!(out, v)
    end
    return out
end

# ----------------------------------------------------------------- the generator
struct Kind
    name::String
    sets::Vector{IndexSet}
    rule::Symbol                   #one of :none, :same (all slots at one level) or :opposite (a δ)
    sym::Any                       #symmetry of its two slots, 0, 1 or -1, :deriv for two commuting partials, or
                                   # ((sign, (slot, slot)), ...) for a longer factor
    build::Function
    sibling::Union{Nothing,String}
end
mutable struct Fac
    kind::Kind
    slots::Vector{Any}
end
struct Term
    facs::Vector{Fac}
    free::Vector{Any}
end
oppo(p) = p == upper ? lower : upper

# ops: with symmetric, nested and odd derivatives too
function setup(ops::Bool=false)
    S = (IndexSet("cf_sym", 3, upper, Metric), IndexSet("cf_eps", 2, upper, EpsilonTensor),
         IndexSet("cf_fe", 2, upper, EpsilonTensor, fermionic), IndexSet("cf_cus", 2, upper, FamFormC),
         IndexSet("cf_gat", 2, upper, FamFormG), IndexSet("cf_sp", 2, upper, SymplecticForm),
         IndexSet("cf_fs", 2, upper, Metric, fermionic))
    tags = Dict(zip(S, ("s", "e", "f", "c", "g", "p", "q")))
    x = Coordinate("cf_x", [S[1]])
    dum = Dict(s => Index(["cf_$(tags[s])d$k" for k in 1:10], s) for s in S)
    free = Dict(s => Index(["cf_$(tags[s])y", "cf_$(tags[s])z"], s) for s in S)
    D(p, T) = Partial("∂", x, p)(T)
    kinds = Dict{IndexSet,Vector{Kind}}()
    for s in S
        t = tags[s]
        cx = s === S[1] ? (x,) : ()
        ks = Kind[
            Kind("V$t", [s], :none, 0, sl -> Tensor("cfV$t", cx..., sl[1]), "W$t"),
            Kind("W$t", [s], :none, 0, sl -> Tensor("cfW$t", cx..., sl[1]), "V$t"),
            Kind("Ψ$t", [s], :none, 0, sl -> Fermion("cfΨ$t", cx..., sl[1]), "Χ$t"),
            Kind("Χ$t", [s], :none, 0, sl -> Fermion("cfΧ$t", cx..., sl[1]), "Ψ$t"),
            Kind("S$t", [s, s], :none, 1, sl -> SymmetricTensor("cfS$t", [sl[1], sl[2]], cx...), "T$t"),
            Kind("F$t", [s, s], :none, -1, sl -> AntisymmetricTensor("cfF$t", [sl[1], sl[2]], cx...), "T$t"),
            Kind("T$t", [s, s], :none, 0, sl -> Tensor("cfT$t", cx..., sl[1], sl[2]), "S$t"),
            Kind("g$t", [s, s], :same, s.metric_type <: AK.SymMetricSuperType ? 1 : -1, sl -> Metric([sl[1], sl[2]]), nothing),
            Kind("δ$t", [s, s], :opposite, 0, sl -> KroneckerDelta(sl[1], sl[2]), nothing)]
        if s === S[1]
            φ = Tensor("cfφ", x); η = Fermion("cfη", x)
            append!(ks, [
                Kind("∂φ", [s], :none, 0, sl -> D(sl[1], φ), "∂η"), Kind("∂η", [s], :none, 0, sl -> D(sl[1], η), "∂φ"),
                Kind("∂V", [s, s], :none, 0, sl -> D(sl[1], Tensor("cfVs", x, sl[2])), "∂W"),
                Kind("∂W", [s, s], :none, 0, sl -> D(sl[1], Tensor("cfWs", x, sl[2])), "∂V"),
                Kind("∂∂φ", [s, s], :none, :deriv, sl -> D(sl[1], D(sl[2], φ)), "∂∂η"),
                Kind("∂∂η", [s, s], :none, :deriv, sl -> D(sl[1], D(sl[2], η)), "∂∂φ"),
                Kind("ε3", [s, s, s], :same, -1, sl -> EpsilonTensor([sl[1], sl[2], sl[3]]), nothing),
                Kind("φ", IndexSet[], :none, 0, sl -> φ, "η"), Kind("η", IndexSet[], :none, 0, sl -> η, "φ")])
        end
        if ops
            xo = s === S[1] ? x : Coordinate("cf_x$t", [s])
            φo, χo = Tensor("cfφo$t", xo), Tensor("cfχo$t", xo)
            U = (n, i) -> Tensor("cf$(n)o$t", xo, i)
            𝒜 = (a, b) -> Derivative("cf𝒜$t", xo, a, b, YoungTableau([1, 1], [1, 2]))
            𝒮 = (a, b) -> Derivative("cf𝒮$t", xo, a, b, YoungTableau([2], [1, 2]))
            N = a -> Derivative("cfN$t", xo, a)
            A12, A34, A23 = (-1, (1, 2)), (-1, (3, 4)), (-1, (2, 3))
            append!(ks, [
                Kind("𝒜φ$t", [s, s], :none, -1, sl -> 𝒜(sl[1], sl[2])(φo), "𝒜χ$t"),
                Kind("𝒜χ$t", [s, s], :none, -1, sl -> 𝒜(sl[1], sl[2])(χo), "𝒜φ$t"),
                Kind("𝒮φ$t", [s, s], :none, 1, sl -> 𝒮(sl[1], sl[2])(φo), "𝒜φ$t"),
                Kind("𝒜U$t", [s, s, s], :none, (A12,), sl -> 𝒜(sl[1], sl[2])(U("U", sl[3])), "𝒜Y$t"),
                Kind("𝒜Y$t", [s, s, s], :none, (A12,), sl -> 𝒜(sl[1], sl[2])(U("Y", sl[3])), "𝒜U$t"),
                Kind("𝒜𝒜φ$t", [s, s, s, s], :none, (A12, A34), sl -> 𝒜(sl[1], sl[2])(𝒜(sl[3], sl[4])(φo)), "𝒜𝒜χ$t"),
                Kind("𝒜𝒜χ$t", [s, s, s, s], :none, (A12, A34), sl -> 𝒜(sl[1], sl[2])(𝒜(sl[3], sl[4])(χo)), "𝒜𝒜φ$t"),
                Kind("N𝒜φ$t", [s, s, s], :none, (A23,), sl -> N(sl[1])(𝒜(sl[2], sl[3])(φo)), "𝒜Nφ$t"),
                Kind("𝒜Nφ$t", [s, s, s], :none, (A12,), sl -> 𝒜(sl[1], sl[2])(N(sl[3])(φo)), "N𝒜φ$t"),
                Kind("NU$t", [s, s], :none, 0, sl -> N(sl[1])(U("U", sl[2])), "NY$t"),
                Kind("NY$t", [s, s], :none, 0, sl -> N(sl[1])(U("Y", sl[2])), "NU$t")])
        end
        kinds[s] = ks
    end
    byname = Dict(k.name => k for s in S for k in kinds[s])
    return (sets=S, tags=tags, dum=dum, free=free, kinds=kinds, byname=byname)
end

build(T::Term) = foldl(*, [f.kind.build(f.slots) for f in T.facs]; init=1)
copyterm(T::Term) = Term([Fac(f.kind, copy(f.slots)) for f in T.facs], copy(T.free))
isuserform(s) = s.metric_type === FamFormC || s.metric_type === FamFormG

function randterm(r::Rng, U)
    for attempt in 1:500
        s1 = pick(r, U.sets); s2 = coin(r, 0.25) ? pick(r, U.sets) : s1
        kinds = [pick(r, U.kinds[pick(r, (s1, s2))]) for _ in 1:(Int(next!(r) % 4) + 1)]
        slots = [(f, k) for f in eachindex(kinds) for k in eachindex(kinds[f].sets)]
        isempty(slots) && continue
        lvl = Dict{Tuple{Int,Int},Any}()
        for (f, kd) in enumerate(kinds)
            L = coin(r) ? upper : lower
            kd.rule === :same && for k in eachindex(kd.sets); lvl[(f, k)] = L; end
            kd.rule === :opposite && (lvl[(f, 1)] = L; lvl[(f, 2)] = oppo(L))
        end
        setof(a) = kinds[a[1]].sets[a[2]]
        ok(a, b) = setof(a) === setof(b) && a != b && !(haskey(lvl, a) && haskey(lvl, b) && lvl[a] == lvl[b]) &&
                   !(a[1] == b[1] && kinds[a[1]].rule === :same)
        order = shuffled(r, slots)
        used = Set{Tuple{Int,Int}}(); pairs = Tuple{Tuple{Int,Int},Tuple{Int,Int}}[]
        for a in order
            (a in used || !coin(r, 0.85)) && continue
            cands = [b for b in order if !(b in used) && ok(a, b)]
            isempty(cands) && continue
            b = pick(r, cands)
            push!(pairs, (a, b)); push!(used, a); push!(used, b)
        end
        freesl = [a for a in slots if !(a in used)]
        length(freesl) <= 2 || continue
        assign = Dict{Tuple{Int,Int},Any}(); nd = Dict{IndexSet,Int}(); nf = Dict{IndexSet,Int}()
        for (a, b) in pairs
            s = setof(a)
            nd[s] = get(nd, s, 0) + 1
            i = U.dum[s][nd[s]]
            la = haskey(lvl, a) ? lvl[a] : haskey(lvl, b) ? oppo(lvl[b]) : (coin(r) ? upper : lower)
            assign[a] = i => la; assign[b] = i => oppo(la)
        end
        free = Any[]
        for a in freesl
            s = setof(a)
            nf[s] = get(nf, s, 0) + 1
            nf[s] <= 2 || @goto again
            assign[a] = U.free[s][nf[s]] => (haskey(lvl, a) ? lvl[a] : (coin(r) ? upper : lower))
            push!(free, U.free[s][nf[s]])
        end
        T = Term([Fac(kinds[f], Any[assign[(f, k)] for k in eachindex(kinds[f].sets)]) for f in eachindex(kinds)], free)
        try
            build(T)
        catch
            continue
        end
        return T
        @label again
    end
    error("no term generated")
end

"""A term equal to `T` up to a sign: `(T′, s)` with `T′ = sT`."""
function rewrite(r::Rng, U, T::Term)
    V = copyterm(T)
    s = 1
    for _ in 1:(Int(next!(r) % 3) + 1)
        k = Int(next!(r) % 6) + 1
        if k == 1                                       #rename the dummies of each set
            for st in U.sets
                olds = unique([f.slots[j][1] for f in V.facs for j in eachindex(f.slots) if f.slots[j][1] in U.dum[st]])
                isempty(olds) && continue
                mp = Dict(zip(olds, shuffled(r, U.dum[st])[1:length(olds)]))
                for f in V.facs, j in eachindex(f.slots)
                    (i, p) = f.slots[j]
                    haskey(mp, i) && (f.slots[j] = mp[i] => p)
                end
            end
        elseif k == 2                                   #reorder the factors, with the graded sign
            perm = shuffled(r, collect(eachindex(V.facs)))
            odd = [isodd(AK.grading(f.kind.build(f.slots))) for f in V.facs]
            n = count(((i, j),) -> i < j && odd[perm[i]] && odd[perm[j]] && perm[i] > perm[j],
                      Iterators.product(eachindex(perm), eachindex(perm)))
            V.facs[:] = V.facs[perm]
            isodd(n) && (s = -s)
        elseif k == 3                                   #raise/lower a dummy pair
            ends = Dict{Any,Vector{Tuple{Int,Int}}}()
            for (fi, f) in enumerate(V.facs), j in eachindex(f.slots)
                f.kind.rule === :none && !(f.slots[j][1] in U.free[f.kind.sets[j]]) &&
                    push!(get!(ends, f.slots[j][1], Tuple{Int,Int}[]), (fi, j))
            end
            cands = [i for (i, e) in ends if length(e) == 2]
            isempty(cands) && continue
            i = pick(r, cands)
            for (fi, j) in ends[i]
                V.facs[fi].slots[j] = i => oppo(V.facs[fi].slots[j][2])
            end
            i.index_set.metric_type <: AK.SymMetricSuperType || (s = -s)
        elseif k == 4                                   #swap the slots of a symmetric or antisymmetric factor
            cands = [f for f in V.facs if (f.kind.sym isa Int && f.kind.sym != 0) || f.kind.sym isa Tuple]
            isempty(cands) && continue
            f = pick(r, cands)
            sg, (a, b) = f.kind.sym isa Tuple ? pick(r, f.kind.sym) : (f.kind.sym, shuffled(r, collect(eachindex(f.slots)))[1:2])
            f.slots[a], f.slots[b] = f.slots[b], f.slots[a]
            sg == -1 && (s = -s)
        elseif k == 5                                   #commute two partials
            cands = [f for f in V.facs if f.kind.sym === :deriv]
            isempty(cands) && continue
            f = pick(r, cands)
            f.slots[1], f.slots[2] = f.slots[2], f.slots[1]
        else                                            #lower an index through the metric, with the sign antisym_contraction gives
            ends = [(fi, j) for (fi, f) in enumerate(V.facs) for j in eachindex(f.slots)
                    if f.kind.rule === :none && f.slots[j][2] == lower && !(f.slots[j][1] in U.free[f.kind.sets[j]])]
            isempty(ends) && continue
            (fi, j) = pick(r, ends)
            i = V.facs[fi].slots[j][1]
            st = i.index_set
            used = Set(f.slots[jj][1] for f in V.facs for jj in eachindex(f.slots))
            fresh = [d for d in U.dum[st] if !(d in used)]
            isempty(fresh) && continue
            V.facs[fi].slots[j] = fresh[1] => upper
            push!(V.facs, Fac(U.byname["g$(U.tags[st])"], Any[i => lower, fresh[1] => lower]))
            st.metric_type <: AK.SymMetricSuperType ||
                (s *= AK.antisym_contraction(Metric([i => lower, fresh[1] => lower]), 2))
        end
    end
    return V, s
end

"""A term that differs from `T`: a field swapped for its sibling, or two pairs reconnected."""
function perturb(r::Rng, U, T::Term)
    V = copyterm(T)
    cands = [f for f in V.facs if f.kind.sibling !== nothing]
    if coin(r) && !isempty(cands)
        f = pick(r, cands)
        f.kind = U.byname[f.kind.sibling]
        return V
    end
    ends = [(fi, j) for (fi, f) in enumerate(V.facs) for j in eachindex(f.slots) if !(f.slots[j][1] in U.free[f.kind.sets[j]])]
    for _ in 1:20
        length(ends) < 2 && return nothing
        a, b = pick(r, ends), pick(r, ends)
        (ia, pa) = V.facs[a[1]].slots[a[2]]; (ib, pb) = V.facs[b[1]].slots[b[2]]
        (ia != ib && pa == pb && ia.index_set === ib.index_set) || continue
        V.facs[a[1]].slots[a[2]] = ib => pa
        V.facs[b[1]].slots[b[2]] = ia => pb
        return V
    end
    return nothing
end

function run(ncases, seed, verbose, ops::Bool=false)
    U = setup(ops)
    m = Model(seed, U.sets)
    r = Rng(0x9e37_79b9_7f4a_7c15 ⊻ UInt64(seed))
    missed = Dict{String,Int}()
    for case in 1:ncases
        T = randterm(r, U)
        E = build(T)
        E isa Number && continue
        vT = values_at(m, E, T.free)
        # values kept, and nothing nonzero dropped
        for (nm, f) in (("simplify", simplify), ("hard_simplify", hard_simplify), ("collect_terms", e -> AK.collect_terms(TensorExpression(e))),
                        ("drop_zeros", drop_zeros), ("hard_simplify, dimensional", e -> hard_simplify(e; dimensional=true)))
            res = f(E)
            ok = allclose(vT, values_at(m, res, T.free))
            ok || println("case $case: $nm changes the value of $E: ⇒ $res")
            @test ok
        end
        # a term whose value is zero that drop_zeros keeps is counted, not failed
        if allzero(vT) && !isZeroTens(drop_zeros(E))
            missed["drop_zeros"] = get(missed, "drop_zeros", 0) + 1
            verbose && println("missed (drop_zeros): $E")
        end
        # equal up to sign: T - sT' has value zero, before and after simplifying
        V, s = rewrite(r, U, T)
        E1 = TensorExpression(E) - s * TensorExpression(build(V))
        ok = allzero(values_at(m, E1, T.free))
        ok || println("case $case: the generator's rewrite is not equal: $E, $(s)·$(build(V))")
        @test ok
        ok = allclose(values_at(m, E1, T.free), values_at(m, drop_zeros(E1), T.free))
        ok || println("case $case: drop_zeros changes the value of $E1")
        @test ok
        for (nm, f) in (("simplify", simplify), ("hard∘simplify", e -> hard_simplify(simplify(e))))
            res = f(E1)
            ok = allzero(values_at(m, res, T.free))
            ok || println("case $case: $nm gives a nonzero value to $E1 ⇒ $res")
            @test ok
            if !isZeroTens(TensorExpression(res))
                cls = (any(f -> any(isuserform, f.kind.sets), vcat(T.facs, V.facs)) ? "a user's form, " : "") * nm
                missed[cls] = get(missed, cls, 0) + 1
                verbose && println("missed ($cls): $E  vs  $(s)·$(build(V))  ⇒ $res")
            end
        end
        # different: T - T'' does not cancel when its value is not zero
        W = perturb(r, U, T)
        W === nothing && continue
        EW = try build(W) catch; continue end
        E2 = TensorExpression(E) - TensorExpression(EW)
        v2 = values_at(m, E2, T.free)
        allzero(v2) && continue
        for (nm, f) in (("simplify", simplify), ("hard_simplify", hard_simplify), ("collect_terms", e -> AK.collect_terms(e)),
                        ("drop_zeros", drop_zeros), ("hard_simplify, dimensional", e -> hard_simplify(e; dimensional=true)))
            res = f(E2)
            ok = !isZeroTens(TensorExpression(res)) && allclose(v2, values_at(m, res, T.free))
            ok || println("case $case: $nm loses $E2 ⇒ $res")
            @test ok
        end
    end
    verbose && println("cancellations missed, by kind: ", missed)
    return missed
end
end # module

@testset "Families that must and must not cancel" begin
    _CancellationFamilies.run(parse(Int, get(ENV, "FAM_CASES", "150")), parse(Int, get(ENV, "FAM_SEED", "1")),
                              haskey(ENV, "FAM_VERBOSE"))
end
@testset "Families with derivatives that carry a symmetry, nest, or are odd" begin
    _CancellationFamilies.run(parse(Int, get(ENV, "FAM_CASES", "150")), parse(Int, get(ENV, "FAM_SEED", "1")),
                              haskey(ENV, "FAM_VERBOSE"), true)
end
