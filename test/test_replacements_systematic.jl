# seeded xorshift for the generated cases
mutable struct _SysRng; s::UInt64; end
# matrices for the non-commuting cases
@matrix SysIxMx      #indexed
@matrix SysAlgMx     #index-free

@testset "Replacement patterns, systematically" begin

# generated terms and patterns, checked against properties:
#  identity      replacing a pattern by itself changes nothing
#  completeness  a marker leaves no match, by a brute-force matcher
#  existence     a match exists exactly when that matcher finds one
#  parsing       every way of writing a pattern string parses to its slots
#  value         with explicit matrices, replacing by a copy keeps the value
# failing cases are printed
#    SYS_CASES=5000 SYS_SEED=0x1234 julia --project=. test/runtests.jl

A_ = Alakazam
terms_ = A_.terms; inds_ = A_.indices; name_ = A_.name

_next!(r::_SysRng) = (x = r.s; x ⊻= x << 13; x ⊻= x >> 7; x ⊻= x << 17; r.s = x)
_rand(r::_SysRng, n::Int) = Int(_next!(r) % UInt64(n)) + 1                 #1:n
_rand(r::_SysRng, v::AbstractVector) = v[_rand(r, length(v))]
_coin(r::_SysRng, p=0.5) = (_next!(r) % 10_000) < p * 10_000
function _shuffle!(r::_SysRng, v)
    for i in length(v):-1:2
        j = _rand(r, i); v[i], v[j] = v[j], v[i]
    end
    v
end

# symmetric, antisymmetric, a symmetric twin with the same index names, and graded
Ssym = IndexSet("sys_sym", 4, upper)
Seps = IndexSet("sys_eps", 2, EpsilonTensor, upper)
Stwin = IndexSet("sys_twin", 3, upper)
Sferm = IndexSet("sys_ferm", 2, upper, Alakazam.fermionic)
_NAMES = ["μ", "ν", "ρ", "σ", "κ", "λ", "α", "β", "γ", "δ", "ε", "ζ"]
pool = Dict(Ssym => Index(_NAMES, Ssym), Seps => Index(["a", "b", "c", "d", "e", "f", "g", "h", "i", "j", "k", "l"], Seps),
            Stwin => Index(_NAMES, Stwin), Sferm => Index(["m", "n", "o", "p", "q", "r", "s", "t", "u", "v", "w", "y"], Sferm))

# each name has one signature: the sets of its slots and its symmetry
sigs = Dict(
    "A" => ([Ssym], :plain), "B" => ([Ssym], :plain), "C" => ([Ssym, Ssym], :plain),
    "D" => ([Ssym, Seps], :plain), "E" => ([Seps], :plain), "F" => ([Sferm], :plain),
    "G" => ([Stwin], :plain), "H" => ([Ssym, Ssym], :sym), "K" => ([Seps, Seps], :anti),
    "L" => (IndexSet[], :plain), "M" => ([Ssym, Stwin], :plain),
    # a fermion, a δ on each set, and matrices: X and Y with no relation, V commuting with X
    "ψ" => ([Ssym], :ferm), "X" => ([Ssym], :mat), "Y" => ([Stwin], :mat), "V" => ([Seps], :mat),
    "δs" => ([Ssym, Ssym], :delta), "δt" => ([Stwin, Stwin], :delta), "δe" => ([Seps, Seps], :delta),
    "δf" => ([Sferm, Sferm], :delta),
)
_TNAMES = sort!(collect(keys(sigs)))
function mk(nm, slots)
    s = sigs[nm][2]
    s === :sym ? SymmetricTensor(nm, slots) : s === :anti ? AntisymmetricTensor(nm, slots) :
    s === :ferm ? Fermion(nm, slots) : s === :mat ? SysIxMx(nm, slots) :
    s === :delta ? KroneckerDelta(slots) : Tensor(nm, slots)
end
A_.add_commutator!(1, mk("V", [pool[Seps][1] => upper]), mk("X", [pool[Ssym][1] => upper]), 0)

"""
A random term of `n` factors, each slot free or one end of a dummy pair.
"""
function gen_term(r, n; sigs=sigs, pool=pool, mk=mk, names_=_TNAMES)
    names = [_rand(r, names_) for _ in 1:n]
    slots = [(f, k, S) for (f, nm) in enumerate(names) for (k, S) in enumerate(sigs[nm][1])]
    _shuffle!(r, slots)
    assign = Dict{Tuple{Int,Int},Pair}()
    used = Dict(S => 0 for S in keys(pool))
    pending = Dict{IndexSet,Any}()
    for (f, k, S) in slots
        if haskey(pending, S) && _coin(r, 0.7)                     #close a dummy pair
            (f0, k0, idx, p0) = pop!(pending, S)
            assign[(f, k)] = idx => (p0 == upper ? lower : upper)
        else
            used[S] += 1
            idx = pool[S][used[S]]
            p = _coin(r) ? upper : lower
            assign[(f, k)] = idx => p
            _coin(r, 0.6) && !haskey(pending, S) && (pending[S] = (f, k, idx, p))
        end
    end
    for (f, nm) in enumerate(names)
        sigs[nm][2] === :delta || continue
        (assign[(f, 1)][2] == assign[(f, 2)][2] || assign[(f, 1)][1] == assign[(f, 2)][1]) &&
            return gen_term(r, n; sigs, pool, mk, names_)
    end
    fs = [mk(nm, [assign[(f, k)] for k in eachindex(sigs[nm][1])]) for (f, nm) in enumerate(names)]
    return A_.TensorTerm(A_.TensorSuperType[fs...])
end
"""The factor `t` with indices `slots`, keeping its type and data."""
rebuild(t, slots) = typeof(t)(A_.data(t), slots)

"""
A pattern from factors of `T` (`fromterm`) or a new term, and a replacement reproducing the match.
"""
function gen_pattern(r, T; fromterm=_coin(r, 0.75), gen=r -> gen_term(r, _rand(r, 2)))
    src = fromterm ? terms_(T)[_shuffle!(r, collect(eachindex(terms_(T))))[1:min(end, 1 + _rand(r, 3) - 1)]] :
                     terms_(gen(r))
    wild = Dict{UInt64,String}()                     #one wildcard per expression index
    nmwild = Dict{String,String}()
    typed = _coin(r, 0.6)
    pfs, rfs = A_.TensorSuperType[], A_.TensorSuperType[]
    flipnames = Set{String}()
    for t in src
        nm = name_(t)
        pn, rn = nm, nm
        if _coin(r, 0.25)
            w = get!(nmwild, nm, "?" * string('P' + length(nmwild)))
            pn, rn = w, "?" * w                      #??P adopts the matched object
        end
        ps, rs = Pair{A_.IndexTypes,A_.IndexPosition}[], Pair{A_.IndexTypes,A_.IndexPosition}[]
        for (idx, p) in inds_(t)
            if _coin(r, 0.8)
                w = get!(wild, idx.uid, "w$(length(wild) + 1)")
                set = !typed ? nothing : _coin(r, 0.1) ? _rand(r, collect(keys(pool))) : idx.index_set
                wi = set === nothing ? DummyPatternIndex(w) : DummyPatternIndex([w], set)[1]
                push!(ps, wi => p); push!(rs, wi => p)
            else
                push!(ps, idx => p); push!(rs, idx => p)
            end
        end
        push!(pfs, pn == nm ? rebuild(t, ps) : Tensor(pn, ps))
        push!(rfs, rn == nm ? rebuild(t, rs) : Tensor(rn, rs))
    end
    # raise/lower some contracted wildcard pairs, in the pattern and the copy
    for w in unique(i.name for t in pfs for (i, _) in inds_(t) if i isa DummyPatternIndex)
        _coin(r, 0.4) || continue
        ends = [(f, k) for (f, t) in enumerate(pfs) for (k, (i, _)) in enumerate(inds_(t)) if i isa DummyPatternIndex && i.name == w]
        length(ends) == 2 || continue
        any(pfs[f] isa KroneckerDelta for (f, _) in ends) && continue      #a δ has one slot up, one down
        for fs in (pfs, rfs), (f, k) in ends
            ii = copy(inds_(fs[f])); (i, p) = ii[k]; ii[k] = i => (p == upper ? lower : upper)
            A_.set_indices!(fs[f], ii)
        end
    end
    return A_.TensorTerm(pfs), A_.TensorTerm(rfs)
end

# ------------------------------------------------------------------ the reference matcher
# brute force: distinct factors, consistent wildcards on their sets, levels equal unless a
# contracted pair can turn, (anti)symmetric slots in any order, movable into order
crossable(a, b) = A_.can_swap(a, b) || A_.has_commutation_rel(a, b)
"""Every permutation of 1:n."""
sys_perms(n) = n == 1 ? [[1]] : [insert!(copy(p), k, n) for p in sys_perms(n - 1) for k in 1:n]
sys_parity(σ) = iseven(count(σ[i] > σ[j] for i in eachindex(σ) for j in (i+1):length(σ))) ? 1 : -1
"""
The slot orders `t`'s symmetry allows, as `(σ, sign)`; only the one written unless `e` has the same
tableaux.
"""
function sys_slot_orders(t, e=t)
    out = [(collect(eachindex(inds_(t))), 1)]
    (t isa A_.TensorSuperType && !(t isa A_.OperatorSuperType)) || return out
    for tab in A_.tableaux(t)
        sl = tab.index_assignment
        (length(sl) >= 2 && (length(tab.row_lengths) == 1 || all(==(1), tab.row_lengths))) || continue
        any(==(tab), A_.tableaux(e)) || continue
        anti = length(tab.row_lengths) > 1
        n = length(out)
        for σ in sys_perms(length(sl))
            issorted(σ) && continue
            for j in 1:n
                o, s = out[j]
                o2 = copy(o); o2[sl] = o[sl[σ]]
                push!(out, (o2, anti ? s * sys_parity(σ) : s))
            end
        end
    end
    return out
end
function gatherable(fs, order)
    a = minimum(order)
    for (k, p) in enumerate(order), x in a:(p-1)
        x in order[1:k-1] || crossable(fs[x], fs[p]) || return false
    end
    return true
end
function ref_matches(P, fs, T)
    _ref_matches(P, fs, T, false) && return true
    # last, a free wildcard at the other level (A_._free_flip_ok), when nothing matches as written
    return _ref_matches(P, fs, T, true)
end
function _ref_matches(P, fs, T, freeflip::Bool)
    pf = terms_(P)
    cnt = Dict{UInt64,Int}()
    for t in terms_(T), (i, _) in inds_(t); cnt[i.uid] = get(cnt, i.uid, 0) + 1; end
    lv = Dict{String,Vector{A_.IndexPosition}}()
    for t in pf, (i, p) in inds_(t)
        i isa DummyPatternIndex && push!(get!(Vector{A_.IndexPosition}, lv, i.name), p)
    end
    contracted(w) = (ps = lv[w]; length(ps) == 2 && ps[1] != ps[2])
    # a pair with an end on a δ or a metric is not raised/lowered
    keep = Set(i.uid for t in terms_(T) if A_._keeps_levels(t) for (i, _) in inds_(t))
    turnable(e) = get(cnt, e.uid, 0) == 2 && !(e.uid in keep) && e.index_set.metric_type !== nothing &&
                  (e.index_set.metric_type <: A_.SymMetricSuperType || e.index_set.metric_type <: A_.AntisymMetricSuperType)
    found = Ref(false)
    function go(j, taken, names, binds)
        found[] && return
        j > length(pf) && (gatherable(fs, collect(taken)) && (found[] = true); return)
        p = pf[j]
        for (q, e) in enumerate(fs)
            q in taken && continue
            pn = name_(p)
            nb = copy(names)
            if startswith(pn, "?")
                e isa A_.OperatorSuperType && continue          #a wildcard name does not match an operator
                haskey(nb, pn) && nb[pn] != name_(e) && continue
                nb[pn] = name_(e)
            elseif pn != name_(e)
                continue
            end
            length(inds_(p)) == length(inds_(e)) || continue
            named = !startswith(pn, "?")
            # a free wildcard binds at the other level only with the slots as written
            for (σ, _) in (freeflip ? sys_slot_orders(p, p)[1:1] : sys_slot_orders(p, e))
                b = copy(binds); ok = true
                for (k, ((pi_, pl), (ei, el))) in enumerate(zip(inds_(p)[σ], inds_(e)))
                    if pi_ isa DummyPatternIndex
                        (isempty(pi_.index_set.name) || pi_.index_set == ei.index_set) || (ok = false; break)
                        (pl == el || (contracted(pi_.name) && turnable(ei)) ||
                         (freeflip && named && length(lv[pi_.name]) == 1 && A_._free_flip_ok(e, k))) || (ok = false; break)
                        haskey(b, pi_.name) && b[pi_.name] != ei.uid && (ok = false; break)
                        b[pi_.name] = ei.uid
                    else
                        (pi_.uid == ei.uid && pl == el) || (ok = false; break)
                    end
                end
                ok || continue
                go(j + 1, (taken..., q), nb, b)
            end
        end
    end
    go(1, (), Dict{String,String}(), Dict{String,UInt64}())
    return found[]
end

# ------------------------------------------------------------------ the properties
"""
Is `got` the term `T` up to order, dummies and symmetry, with the sign those cost?
"""
function same(got, T)
    sms = collect(A_.summands(TensorExpression(got)))
    length(sms) == 1 || return false
    (c, tt) = sms[1]
    gf, tf = terms_(tt), terms_(T)
    length(gf) == length(tf) || return false
    occ(fs) = (d = Dict{UInt64,Int}(); for t in fs, (x, _) in inds_(t); d[x.uid] = get(d, x.uid, 0) + 1; end; d)
    gocc, tocc = occ(gf), occ(tf)
    order = Vector{Vector{Int}}(undef, length(gf))       #the order of each factor's slots compared
    function sign_of(perm)
        sgn, seen = 1, Set{UInt64}()
        for (i, g) in enumerate(gf), (k, (x, p)) in enumerate(inds_(g)[order[i]])
            p == inds_(tf[perm[i]])[k][2] && continue
            gocc[x.uid] == 2 || return nothing                    #a free index keeps its level
            x.uid in seen && continue
            push!(seen, x.uid)
            x.index_set.metric_type <: A_.AntisymMetricSuperType && (sgn = -sgn)
        end
        for i in eachindex(gf), j in (i+1):length(gf)        #matrices keep their order unless they can swap
            gf[i] isa A_.MatrixSuperType && gf[j] isa A_.MatrixSuperType && perm[i] > perm[j] &&
                !A_.can_swap(gf[i], gf[j]) && return nothing
        end
        odd = [A_.grading(t) % 2 == 1 for t in gf]
        for i in eachindex(gf), j in (i+1):length(gf)
            odd[i] && odd[j] && perm[i] > perm[j] && (sgn = -sgn)
        end
        return sgn
    end
    function rec(i, perm, used, map, ssym)
        if i > length(gf)
            s = sign_of(perm)
            return s !== nothing && c * s * ssym == 1
        end
        g = gf[i]
        for j in eachindex(tf)
            (used[j] || name_(tf[j]) != name_(g) || length(inds_(tf[j])) != length(inds_(g))) && continue
            for (σ, sσ) in sys_slot_orders(g, tf[j])
                m2 = copy(map); ok = true
                for ((x, _), (y, _)) in zip(inds_(g)[σ], inds_(tf[j]))
                    if gocc[x.uid] == 2
                        get(tocc, y.uid, 0) == 2 || (ok = false; break)
                        haskey(m2, x.uid) ? (m2[x.uid] == y.uid || (ok = false; break)) :
                            (y.uid in values(m2) ? (ok = false; break) : (m2[x.uid] = y.uid))
                    else
                        x.uid == y.uid || (ok = false; break)
                    end
                end
                ok || continue
                used[j] = true; perm[i] = j; order[i] = σ
                rec(i + 1, perm, used, m2, ssym * sσ) && return true
                used[j] = false
            end
        end
        return false
    end
    return rec(1, zeros(Int, length(gf)), falses(length(tf)), Dict{UInt64,UInt64}(), 1)
end
show_case(lbl, T, P, R) = (println("  FAILED $lbl\n    term        $T\n    pattern     $P\n    replacement $R"); false)

"""A marker to replace by: `Zmk` times a tensor carrying the pattern's free indices."""
function marker(P)
    seen = Dict{Any,Any}()
    for t in terms_(P), (i, p) in inds_(t)
        k = i isa DummyPatternIndex ? i.name : i.uid
        seen[k] = haskey(seen, k) ? nothing : (i => p)
    end
    free = sort!(Pair{A_.IndexTypes,A_.IndexPosition}[v for v in values(seen) if v !== nothing], by=x -> (x[1].name, x[1].index_set.name))
    Z = Tensor("Zmk")
    isempty(free) && return Z
    return Z * Tensor("Wmk" * join(string(x[1].index_set.name, x[2]) for x in free), free)
end

function check_case(r, T, P, R)
    fs = terms_(T)
    exists = ref_matches(P, fs, T)
    # identity
    got = try replace_pattern(TensorExpression(T), P, TensorExpression(R)) catch e; e end
    got isa Exception && return show_case("identity threw $(sprint(showerror, got))", T, P, R)
    same(got, T) || return show_case("identity: got $got", T, P, R)
    # existence and completeness
    M = marker(P)
    out = try replace_pattern(TensorExpression(T), P, TensorExpression(M)) catch e; e end
    out isa Exception && return show_case("marker threw $(sprint(showerror, out))", T, P, M)
    sms = collect(A_.summands(out))
    length(sms) == 1 || return show_case("marker gave $(length(sms)) terms: $out", T, P, M)
    (c, tt) = sms[1]
    k = count(t -> name_(t) == "Zmk", terms_(tt))
    exists == (k > 0) || return show_case("exists=$exists but $k replacements", T, P, M)
    rest = [t for t in terms_(tt) if !(name_(t) == "Zmk" || startswith(name_(t), "Wmk"))]
    ref_matches(P, rest, tt) && return show_case("a match is left after replacing: $out", T, P, M)
    # repeat=false makes one replacement when there is a match
    one = try replace_pattern(TensorExpression(T), P, TensorExpression(M), false) catch e; e end
    one isa Exception && return show_case("repeat=false threw $(sprint(showerror, one))", T, P, M)
    k1 = sum(count(t -> name_(t) == "Zmk", terms_(t2)) for (_, t2) in A_.summands(one); init=0)
    k1 == (exists ? 1 : 0) || return show_case("repeat=false made $k1 replacements", T, P, M)
    return true
end

rng = _SysRng(0x5eed_a1a2_a3a4_a5a6 ⊻ parse(UInt64, get(ENV, "SYS_SEED", "0")))
fails = Ref(0)
for case in 1:parse(Int, get(ENV, "SYS_CASES", "1000"))
    T = gen_term(rng, 1 + _rand(rng, 4))
    P, R = gen_pattern(rng, T)
    ok = try check_case(rng, T, P, R) catch e; show_case("check threw $(sprint(showerror, e))", T, P, R) end
    ok || (fails[] += 1)
end
@test fails[] == 0

# slots as a pattern string: TeX groups, a lone index without braces, or staggered with *
function spec_string(r, nm, slots; staggered=false)
    s = nm
    if staggered        #each group skips the slots already written with '*', as in "A^{x}_{*y}"
        k = 1
        while k <= length(slots)
            pos = slots[k][2]
            run = k
            while run < length(slots) && slots[run+1][2] == pos; run += 1; end
            s *= (pos == upper ? "^{" : "_{") * "*"^(k-1) * join(x[1] for x in slots[k:run]) * "}"
            k = run + 1
        end
        return s
    end
    k = 1
    while k <= length(slots)
        pos = slots[k][2]
        run = k
        while run < length(slots) && slots[run+1][2] == pos && _coin(r, 0.7); run += 1; end
        body = join(x[1] for x in slots[k:run])
        s *= (pos == upper ? "^" : "_") * (run == k && _coin(r, 0.4) ? body : "{" * body * "}")
        k = run + 1
    end
    return s
end

# ------------------------------------------------------------------ strings against tensors
# a pattern string replaces the same as the pattern built from tensors
_uniq = (Seps, Sferm)
function as_string(r, P)
    s = ""
    for t in terms_(P)
        slots = [(i isa DummyPatternIndex ? "?" * i.name : i.name, p) for (i, p) in inds_(t)]
        s *= spec_string(r, name_(t), slots; staggered=_coin(r, 0.3))
    end
    return s
end
"""A generated pattern a string can express, its factors with their registered symmetry."""
function stringable(r, T)
    P, _ = gen_pattern(r, T)
    wl = Dict{String,String}()
    letter(n) = get!(wl, n, string("xyzuvtqs"[length(wl)+1]))
    pfs = A_.TensorSuperType[]
    for t in terms_(P)
        ii = Pair{A_.IndexTypes,A_.IndexPosition}[(i isa DummyPatternIndex || !(i.index_set in _uniq)) ?
              (DummyPatternIndex(letter(i isa DummyPatternIndex ? i.name : "lit" * i.name * i.index_set.name)) => p) : (i => p)
              for (i, p) in inds_(t)]
        push!(pfs, Tensor(name_(t), ii))
    end
    return A_._registered_symmetries!(A_.TensorTerm(pfs))
end
srng = _SysRng(0x57a1_9e00_b00b_1e55 ⊻ parse(UInt64, get(ENV, "SYS_SEED", "0")))
sfails = Ref(0)
for case in 1:parse(Int, get(ENV, "SYS_CASES", "1000")) ÷ 2
    T = gen_term(srng, 1 + _rand(srng, 4))
    P = stringable(srng, T)
    str = as_string(srng, P)
    M = marker(P)
    a = try replace_pattern(TensorExpression(T), str, TensorExpression(M)) catch e; e end
    b = try replace_pattern(TensorExpression(T), P, TensorExpression(M)) catch e; e end
    agree = !(a isa Exception) && !(b isa Exception) &&
            (cb = only(collect(A_.summands(b)))[1]; same(cb * a, only(collect(A_.summands(b)))[2]))
    agree || (println("  STRING FAILED \"$str\"\n    term $T\n    pattern $P\n    string -> $a\n    tensors -> $b"); sfails[] += 1)
end
@test sfails[] == 0

# ------------------------------------------------------------------ sums
# replacement is linear over a sum
lrng = _SysRng(0x1ea7_5e5e_0000_7777 ⊻ parse(UInt64, get(ENV, "SYS_SEED", "0")))
lfails = Ref(0)
for case in 1:parse(Int, get(ENV, "SYS_CASES", "1000")) ÷ 4
    T1 = gen_term(lrng, 1 + _rand(lrng, 3))
    T2 = A_.TensorTerm(A_.TensorSuperType[terms_(T1)..., Tensor("L")])     #a term with the same free indices
    P, _ = gen_pattern(lrng, T1)
    M = marker(P)
    S = 2 * TensorExpression(T1) - 3 * TensorExpression(T2)
    lhs = try replace_pattern(S, P, TensorExpression(M)) catch e; e end
    rhs = try 2 * replace_pattern(TensorExpression(T1), P, TensorExpression(M)) -
              3 * replace_pattern(TensorExpression(T2), P, TensorExpression(M)) catch e; e end
    ok = !(lhs isa Exception) && !(rhs isa Exception) && isZeroTens(collect_terms(lhs - rhs))
    ok || (println("  SUM FAILED\n    sum $S\n    pattern $P\n    in the sum   $lhs\n    term by term $rhs"); lfails[] += 1)
end
@test lfails[] == 0

# ------------------------------------------------------------------ non-commuting factors, by value
# explicit matrices obeying the registered relations, both sides evaluated
#  index-free: so(3) generators L; Clifford G, commuting with L; W central; U related only to W; a
#  scalar s; two odd θ
#  indexed: γ^μ, {γ^μ,γ^ν} = 2η^{μν}; N^μ with no relation; T^a on a twin set, commuting with γ;
#  vectors; a δ on each set; the θ
eye(n) = [i == j ? 1.0 : 0.0 for i in 1:n, j in 1:n]
function kron_(a, b)
    m, n = size(b)
    out = zeros(size(a, 1) * m, size(a, 2) * n)
    for i1 in axes(a, 1), j1 in axes(a, 2), i2 in 1:m, j2 in 1:n
        out[(i1-1)*m+i2, (j1-1)*n+j2] = a[i1, j1] * b[i2, j2]
    end
    out
end
ε3(i, j, k) = (i - j) * (j - k) * (k - i) / 2
σx, σz, σm = [0.0 1; 1 0], [1.0 0; 0 -1], [0.0 1; 0 0]
fockθ = (kron_(σm, eye(2)), kron_(σz, σm))                    #two anticommuting nilpotent modes
vrng = _SysRng(0x7a1e_0000_1111_2222)
rmat(n) = [(_rand(vrng, 2001) - 1001) / 500 for _ in 1:n, _ in 1:n]
num(c) = Float64(Symbolics.value(c))

"""The value of `x` with its free indices at `fixed` and its dummies summed."""
function value_of(x, val, D, fixed)
    tot = zeros(D, D)
    for (c, tt) in A_.summands(TensorExpression(x))
        fs = terms_(tt)
        dums = unique!(i -> i.uid, [i for f in fs for (i, _) in inds_(f) if !haskey(fixed, i.uid)])
        for d in dums
            count(i -> i.uid == d.uid, [i for f in fs for (i, _) in inds_(f)]) == 2 ||
                error("index $(d.name) is free in the result but not in the term")
        end
        for comps in Iterators.product((1:2 for _ in dums)...)       #every set here has range 2
            env = copy(fixed)
            for (d, v) in zip(dums, comps); env[d.uid] = v; end
            M = eye(D)
            for f in fs
                v = val(f, env)
                M = v isa Number ? v * M : M * v
            end
            tot .+= num(c) .* M
        end
    end
    return tot
end
"""Whether `got` and `T` agree in value at every assignment of `T`'s free indices."""
function same_value(got, T, val, D)
    free = [i for (i, _) in A_.free_indices_ordered(T)]
    for comps in Iterators.product((1:2 for _ in free)...)
        fixed = Dict(i.uid => v for (i, v) in zip(free, comps))
        a, b = value_of(got, val, D, fixed), value_of(T, val, D, fixed)
        maximum(abs, a .- b; init=0.0) <= 1e-8 * (1 + maximum(abs, b; init=0.0)) || return false
    end
    return true
end
count_mk(x) = sum(count(t -> name_(t) == "Zmk", terms_(tt)) for (_, tt) in A_.summands(TensorExpression(x)); init=0)

"""A copy keeps the value; a marker replaces exactly when a match can be brought together."""
function check_value(lbl, T, P, R, val, D)
    exists = ref_matches(P, terms_(T), T)
    for rep in (false, true)
        got = try replace_pattern(TensorExpression(T), P, TensorExpression(R), rep) catch e; e end
        got isa Exception && return show_case("$lbl, repeat=$rep threw $(sprint(showerror, got))", T, P, R)
        ok = try same_value(got, T, val, D) catch e; (println("    ", sprint(showerror, e)); false) end
        ok || return show_case("$lbl, repeat=$rep changed the value: $got", T, P, R)
    end
    # a marked copy, to count the replacements
    R2 = A_.TensorTerm(A_.TensorSuperType[Tensor("Zmk"), terms_(R)...])
    one = try replace_pattern(TensorExpression(T), P, TensorExpression(R2), false) catch e; e end
    one isa Exception && return show_case("$lbl, marked threw $(sprint(showerror, one))", T, P, R2)
    count_mk(one) == (exists ? 1 : 0) ||
        return show_case("$lbl, exists=$exists but $(count_mk(one)) replacements: $one", T, P, R2)
    same_value(one, T, val, D) || return show_case("$lbl, marked copy changed the value: $one", T, P, R2)
    M = marker(P)
    out = try replace_pattern(TensorExpression(T), P, TensorExpression(M)) catch e; e end
    out isa Exception && return show_case("$lbl, marker threw $(sprint(showerror, out))", T, P, M)
    for (_, tt) in A_.summands(out)
        rest = [t for t in terms_(tt) if !(name_(t) == "Zmk" || startswith(name_(t), "Wmk"))]
        ref_matches(P, rest, tt) && return show_case("$lbl, a match is left after replacing: $out", T, P, M)
    end
    return true
end

# index-free
Lmat(i) = [-ε3(i, j, k) for j in 1:3, k in 1:3]
algv = Dict{String,Any}("L$i" => kron_(kron_(Lmat(i), eye(2)), eye(4)) for i in 1:3)
algv["G1"] = kron_(kron_(eye(3), σx), eye(4)); algv["G2"] = kron_(kron_(eye(3), σz), eye(4))
algv["U"] = kron_(rmat(6), eye(4)); algv["W"] = 3 * eye(24); algv["s"] = 1.7
algv["θ1"] = kron_(eye(6), fockθ[1]); algv["θ2"] = kron_(eye(6), fockθ[2])
algv["Zmk"] = 1.0
alg_val(f, env) = algv[name_(f)]
@test maximum(abs, algv["L1"] * algv["L2"] - algv["L2"] * algv["L1"] - algv["L3"]) < 1e-12
@test maximum(abs, algv["G1"] * algv["G2"] + algv["G2"] * algv["G1"]) < 1e-12
@test maximum(abs, algv["θ1"] * algv["θ2"] + algv["θ2"] * algv["θ1"]) < 1e-12
alg(nm) = nm == "s" ? Tensor("s") : startswith(nm, "θ") ? Fermion(nm) : SysAlgMx(nm)
algrels = Any[]
for (i, j, k, sg) in ((1, 2, 3, 1), (2, 3, 1, 1), (1, 3, 2, -1))
    push!(algrels, (1, alg("L$i"), alg("L$j"), sg * TensorExpression(alg("L$k"))))
end
for a in ("L1", "L2", "L3", "G1", "G2", "W")
    push!(algrels, (1, alg(a), alg(a), 0))
    a == "W" || push!(algrels, (1, alg("W"), alg(a), 0))
    startswith(a, "L") && foreach(g -> push!(algrels, (1, alg(a), alg(g), 0)), ("G1", "G2"))
end
push!(algrels, (-1, alg("G1"), alg("G2"), 0)); push!(algrels, (1, alg("W"), alg("U"), 0))
foreach(x -> A_.add_commutator!(x...), algrels)
_ANAMES = ["L1", "L2", "L3", "L1", "L2", "G1", "G2", "G1", "U", "W", "s", "θ1", "θ2"]
function gen_alg(r, n)
    fs = A_.TensorSuperType[]
    for _ in 1:n
        nm = _rand(r, _ANAMES)
        # sometimes the same object twice
        prev = findfirst(f -> name_(f) == nm, fs)
        push!(fs, prev !== nothing && _coin(r, 0.3) ? fs[prev] : alg(nm))
    end
    return A_.TensorTerm(fs)
end
arng = _SysRng(0xa19e_b7a0_0000_3333 ⊻ parse(UInt64, get(ENV, "SYS_SEED", "0")))
afails = Ref(0)
for case in 1:parse(Int, get(ENV, "SYS_CASES", "1000")) ÷ 2
    T = gen_alg(arng, _rand(arng, 6))
    P, R = gen_pattern(arng, T; gen=r -> gen_alg(r, _rand(r, 2)))
    ok = try check_value("index-free", T, P, R, alg_val, 24) catch e; show_case("check threw $(sprint(showerror, e))", T, P, R) end
    ok || (afails[] += 1)
end
@test afails[] == 0
foreach(x -> A_.remove_commutator!(x[2], x[3]), algrels)

# indexed
SE = IndexSet("sys_ncE", 2, upper)
SC = IndexSet("sys_ncC", 2, upper)
poolB = Dict(SE => Index(_NAMES, SE), SC => Index(_NAMES, SC))
sigsB = Dict("γ" => ([SE], :mat), "N" => ([SE], :mat), "T" => ([SC], :mat), "p" => ([SE], :plain),
             "q" => ([SE], :plain), "k" => ([SC], :plain), "δE" => ([SE, SE], :delta), "δC" => ([SC, SC], :delta),
             "θ1" => (IndexSet[], :ferm), "θ2" => (IndexSet[], :ferm))
function mkB(nm, slots)
    s = sigsB[nm][2]
    s === :mat ? SysIxMx(nm, slots) : s === :ferm ? Fermion(nm) : s === :delta ? KroneckerDelta(slots) : Tensor(nm, slots)
end
_BNAMES = ["γ", "γ", "γ", "γ", "N", "T", "T", "p", "q", "k", "δE", "δC", "θ1", "θ2"]
ixv = Dict{String,Any}("γ" => [kron_(kron_(g, eye(2)), eye(4)) for g in (σx, σz)],
                       "N" => [kron_(kron_(rmat(2), eye(2)), eye(4)) for _ in 1:2],
                       "T" => [kron_(kron_(eye(2), rmat(2)), eye(4)) for _ in 1:2],
                       "p" => [1.3, -0.7], "q" => [0.4, 2.1], "k" => [-1.1, 0.9],
                       "θ1" => kron_(eye(4), fockθ[1]), "θ2" => kron_(eye(4), fockθ[2]))
function ix_val(f, env)
    nm = name_(f)
    (nm == "Zmk" || startswith(nm, "Wmk")) && return 1.0
    (f isa KroneckerDelta || f isa Metric) && return env[inds_(f)[1][1].uid] == env[inds_(f)[2][1].uid] ? 1.0 : 0.0
    v = ixv[nm]
    return isempty(inds_(f)) ? v : v[env[inds_(f)[1][1].uid]]
end
@test maximum(abs, ixv["γ"][1] * ixv["γ"][2] + ixv["γ"][2] * ixv["γ"][1]) < 1e-12
e1, e2 = poolB[SE][1], poolB[SE][2]
ixrels = Any[(-1, mkB("γ", [e1 => upper]), mkB("γ", [e2 => upper]), 2 * Metric([e1 => upper, e2 => upper])),
             (1, mkB("T", [poolB[SC][1] => upper]), mkB("γ", [e1 => upper]), 0)]
foreach(x -> A_.add_commutator!(x...), ixrels)
brng = _SysRng(0xb1b1_0000_4444_5555 ⊻ parse(UInt64, get(ENV, "SYS_SEED", "0")))
bfails = Ref(0)
genB(r, n) = gen_term(r, n; sigs=sigsB, pool=poolB, mk=mkB, names_=_BNAMES)
for case in 1:parse(Int, get(ENV, "SYS_CASES", "1000")) ÷ 2
    T = genB(brng, _rand(brng, 6))
    length(A_.free_indices_ordered(T)) > 4 && continue
    P, R = gen_pattern(brng, T; gen=r -> genB(r, _rand(r, 2)))
    ok = try check_value("indexed", T, P, R, ix_val, 16) catch e; show_case("check threw $(sprint(showerror, e))", T, P, R) end
    ok || (bfails[] += 1)
end
@test bfails[] == 0

# ------------------------------------------------------------------ inside derivatives
# patterns in and outside a derivative's operand
xs = Coordinate("x_sys", Ssym)
osig = Dict("P" => 1, "Q" => 2, "R" => 0, "A" => 1, "C" => 2)
_ONAMES = ["P", "Q", "R", "A", "C"]
fld(nm, slots) = nm in ("P", "Q", "R") ? Tensor(nm, slots, xs) : Tensor(nm, slots)
function gen_deriv_term(r)
    nms = [_rand(r, _ONAMES) for _ in 1:(2 + _rand(r, 3))]
    nin = 1 + _rand(r, min(2, length(nms) - 1))            #factors inside the derivative
    slots = [(f, k) for (f, nm) in enumerate(nms) for k in 1:osig[nm]]
    push!(slots, (0, 1))                                     #the derivative's own index
    _shuffle!(r, slots)
    used, open_ = 0, nothing
    assign = Dict{Tuple{Int,Int},Pair}()
    for sl in slots
        if open_ !== nothing && _coin(r, 0.7)
            (idx, p) = open_; open_ = nothing
            assign[sl] = idx => (p == upper ? lower : upper)
        else
            used += 1; idx = pool[Ssym][used]; p = _coin(r) ? upper : lower
            assign[sl] = idx => p
            open_ === nothing && _coin(r, 0.6) && (open_ = (idx, p))
        end
    end
    fs = [fld(nm, [assign[(f, k)] for k in 1:osig[nm]]) for (f, nm) in enumerate(nms)]
    inner = A_.TensorTerm(A_.TensorSuperType[fs[1:nin]...])
    D = PD("∂", inner, xs, assign[(0, 1)])
    return A_.TensorTerm(A_.TensorSuperType[D, fs[nin+1:end]...]), inner
end
count_z(x) = sum((count(t -> name_(t) == "Zmk", terms_(tt)) +
                  sum((t isa A_.OperatorSuperType ? count_z(A_.operand(t)) : 0) for t in terms_(tt); init=0))
                 for (_, tt) in A_.summands(TensorExpression(x)); init=0)
drng = _SysRng(0xde71_0000_aaaa_5555 ⊻ parse(UInt64, get(ENV, "SYS_SEED", "0")))
dfails = Ref(0)
for case in 1:parse(Int, get(ENV, "SYS_CASES", "1000")) ÷ 2
    T, inner = gen_deriv_term(drng)
    src = _coin(drng) ? inner : A_.TensorTerm(A_.TensorSuperType[f for f in terms_(T) if !(f isa A_.OperatorSuperType)])
    isempty(terms_(src)) && (src = inner)
    P, R = gen_pattern(drng, src; fromterm=true)
    got = try replace_pattern(TensorExpression(T), P, TensorExpression(R)) catch e; e end
    # equal as written, or after applying the derivatives
    ok = !(got isa Exception) && (isZeroTens(simplify(got - TensorExpression(T))) ||
                                  isZeroTens(simplify(apply_derivative(got) - apply_derivative(TensorExpression(T)))))
    if ok
        M = marker(P)
        out = try replace_pattern(TensorExpression(T), P, TensorExpression(M)) catch e; e end
        want = ref_matches(P, terms_(inner), inner) || ref_matches(P, terms_(T), T)
        ok = !(out isa Exception) && want == (count_z(out) > 0)
        ok || (got = out isa Exception ? "marker threw $(sprint(showerror, out))" :
                     "marker made $(count_z(out)) replacements, a match exists: $want")
    end
    ok || (println("  DERIVATIVE FAILED\n    term $T\n    pattern $P\n    -> $got"); dfails[] += 1)
end
@test dfails[] == 0

# matrices in an operand, by value: ∂_μ acts as X ↦ [Λ_μ, X], killing the vectors and θ
xE = Coordinate("x_sys_ncE", SE)
Λv = [kron_(kron_(rmat(2), rmat(2)), eye(4)) for _ in 1:2]
mkBx(nm, slots) = sigsB[nm][2] === :mat ? SysIxMx(nm, slots, xE) : mkB(nm, slots)
function ix_val_d(f, env)
    f isa A_.OperatorSuperType || return ix_val(f, env)
    ν = A_.op_indices(f)[1][1]
    out = zeros(16, 16)
    for c in (haskey(env, ν.uid) ? (env[ν.uid],) : (1, 2))      #summed here when the operand contracts it
        e2 = copy(env); e2[ν.uid] = c
        X = value_of(A_.operand(f), ix_val_d, 16, e2)
        out .+= Λv[c] * X .- X * Λv[c]
    end
    return out
end
"""A term from the indexed section with a run of its factors under ∂."""
function gen_dvalue_term(r)
    fs = collect(terms_(gen_term(r, 2 + _rand(r, 3); sigs=sigsB, pool=poolB, mk=mkBx, names_=_BNAMES)))
    i = _rand(r, length(fs)); j = min(length(fs), i + _rand(r, 3) - 1)
    inner = A_.TensorTerm(A_.TensorSuperType[fs[i:j]...])
    free = [(x, p) for (x, p) in A_.free_indices_ordered(A_.TensorTerm(A_.TensorSuperType[fs...])) if x.index_set == SE]
    dix = if !isempty(free) && _coin(r)
        (x, p) = _rand(r, free); x => (p == upper ? lower : upper)
    else
        poolB[SE][end] => (_coin(r) ? upper : lower)
    end
    D = PD("∂", inner, xE, dix)
    return A_.TensorTerm(A_.TensorSuperType[fs[1:i-1]..., D, fs[j+1:end]...]), inner
end
evrng = _SysRng(0xd1ff_0000_6666_7777 ⊻ parse(UInt64, get(ENV, "SYS_SEED", "0")))
evfails = Ref(0)
for case in 1:parse(Int, get(ENV, "SYS_CASES", "1000")) ÷ 2
    T, inner = gen_dvalue_term(evrng)
    length(A_.free_indices_ordered(T)) > 4 && continue
    outer = A_.TensorTerm(A_.TensorSuperType[f for f in terms_(T) if !(f isa A_.OperatorSuperType)])
    src = isempty(terms_(outer)) || _coin(evrng) ? inner : outer
    P, R = gen_pattern(evrng, src; gen=r -> genB(r, _rand(r, 2)))
    ok = try
        lbl = "in a derivative"
        good = true
        for rep in (false, true)
            got = replace_pattern(TensorExpression(T), P, TensorExpression(R), rep)
            same_value(got, T, ix_val_d, 16) || (good = show_case("$lbl, repeat=$rep changed the value: $got", T, P, R); break)
        end
        if good
            # repeat=false: once in the operand and once outside
            want = Int(ref_matches(P, terms_(inner), inner)) + Int(ref_matches(P, terms_(T), T))
            R2 = A_.TensorTerm(A_.TensorSuperType[Tensor("Zmk"), terms_(R)...])
            one = replace_pattern(TensorExpression(T), P, TensorExpression(R2), false)
            good = count_z(one) == want ? same_value(one, T, ix_val_d, 16) ||
                                          show_case("$lbl, marked copy changed the value: $one", T, P, R2) :
                   show_case("$lbl, $want matches but $(count_z(one)) replacements: $one", T, P, R2)
        end
        good
    catch e
        show_case("in a derivative threw $(sprint(showerror, e))", T, P, R)
    end
    ok || (evfails[] += 1)
end
@test evfails[] == 0
foreach(x -> A_.remove_commutator!(x[2], x[3]), ixrels)

# ------------------------------------------------------------------ an antisymmetric metric, by value
# as above, with matrices, indexed fermions and relations used at the other level. Components are
# stored raised: X_a = ε_{ab}X^b, ε^{ab}ε_{bc} = δ^a_c, ε^{12} = 1
#  [Q^a, H] = R^a; [P^a, P^b] = ε^{ab}Zc; U with no relation; fermions χ^a and θ; vectors u, v;
#  S symmetric, K antisymmetric; a δ
SA = IndexSet("sys_ncA", 2, EpsilonTensor, upper)
poolA = Dict(SA => Index(["a", "b", "c", "d", "e", "f", "g", "h", "i", "j", "k", "l"], SA))
sigsA = Dict("Q" => ([SA], :mat), "R" => ([SA], :mat), "H" => (IndexSet[], :mat), "U" => (IndexSet[], :mat),
             "P" => ([SA], :mat), "Zc" => (IndexSet[], :mat),
             "χ" => ([SA], :ferm), "θ" => (IndexSet[], :ferm), "u" => ([SA], :plain), "v" => ([SA], :plain),
             "S" => ([SA, SA], :sym), "K" => ([SA, SA], :anti), "δA" => ([SA, SA], :delta))
function mkA(nm, slots)
    s = sigsA[nm][2]
    s === :mat ? (isempty(slots) ? SysIxMx(nm) : SysIxMx(nm, slots)) :
    s === :ferm ? (isempty(slots) ? Fermion(nm) : Fermion(nm, slots)) :
    s === :delta ? KroneckerDelta(slots) : s === :sym ? SymmetricTensor(nm, slots) :
    s === :anti ? AntisymmetricTensor(nm, slots) : Tensor(nm, slots)
end
εup = [0.0 1; -1 0]; εdn = -εup                       #ε^{ab} and ε_{ab}: εup * εdn = 1
E(i, j) = [k == i && l == j ? 1.0 : 0.0 for k in 1:3, l in 1:3]
hA = [1.0 0.3; 0 -2]
qA = [rmat(2) for _ in 1:2]
fock3 = (kron_(kron_(σm, eye(2)), eye(2)), kron_(kron_(σz, σm), eye(2)), kron_(kron_(σz, σz), σm))
liftA(m) = kron_(kron_(m, eye(3)), eye(8))
liftP(m) = kron_(kron_(eye(2), m), eye(8))
av = Dict{String,Any}("Q" => liftA.(qA), "R" => [liftA(q * hA - hA * q) for q in qA], "H" => liftA(hA),
                      "U" => liftA(rmat(2)), "P" => [liftP(E(1, 2)), liftP(E(2, 3))], "Zc" => liftP(E(1, 3)),
                      "χ" => [kron_(eye(6), fock3[1]), kron_(eye(6), fock3[2])],
                      "θ" => kron_(eye(6), fock3[3]), "u" => [0.8, -1.4], "v" => [1.9, 0.6],
                      "S" => [1.2 -0.4; -0.4 0.7], "K" => [0 1.3; -1.3 0])
function a_val(f, env)
    nm = name_(f)
    (nm == "Zmk" || startswith(nm, "Wmk")) && return 1.0
    ii = inds_(f)
    f isa KroneckerDelta && return env[ii[1][1].uid] == env[ii[2][1].uid] ? 1.0 : 0.0
    if f isa A_.AntisymMetricSuperType
        ii[1][2] == ii[2][2] || error("an ε with one slot up and one down: $f")
        return (ii[1][2] == upper ? εup : εdn)[env[ii[1][1].uid], env[ii[2][1].uid]]
    end
    v = av[nm]
    isempty(ii) && return v
    lowered(k) = (a = env[ii[k][1].uid]; ii[k][2] == upper ? ((a, 1.0),) : ((b, εdn[a, b]) for b in 1:2 if εdn[a, b] != 0))
    length(ii) == 1 && return sum(c * v[b] for (b, c) in lowered(1))
    return sum(c1 * c2 * v[b1, b2] for (b1, c1) in lowered(1) for (b2, c2) in lowered(2))
end
@test maximum(abs, av["χ"][1] * av["χ"][2] + av["χ"][2] * av["χ"][1]) < 1e-12
@test all(maximum(abs, av["P"][i] * av["P"][j] - av["P"][j] * av["P"][i] - εup[i, j] * av["Zc"]) < 1e-12 for i in 1:2, j in 1:2)
@test maximum(abs, av["χ"][1] * av["θ"] + av["θ"] * av["χ"][1]) < 1e-12
a1 = poolA[SA][1]
a2 = poolA[SA][2]
arelsA = Any[(1, mkA("Q", [a1 => upper]), mkA("H", []), TensorExpression(mkA("R", [a1 => upper]))),
             (1, mkA("P", [a1 => upper]), mkA("P", [a2 => upper]), TensorExpression(Metric([a1 => upper, a2 => upper]) * mkA("Zc", [])))]
foreach(x -> A_.add_commutator!(x...), arelsA)
_ANAMESA = ["Q", "Q", "Q", "R", "H", "H", "U", "P", "P", "P", "Zc", "χ", "χ", "θ", "u", "v", "S", "K", "δA"]
genA(r, n) = gen_term(r, n; sigs=sigsA, pool=poolA, mk=mkA, names_=_ANAMESA)
crng = _SysRng(0xe95e_0000_8888_9999 ⊻ parse(UInt64, get(ENV, "SYS_SEED", "0")))
cfails = Ref(0)
for case in 1:parse(Int, get(ENV, "SYS_CASES", "1000")) ÷ 2
    T = genA(crng, 1 + _rand(crng, 5))
    length(A_.free_indices_ordered(T)) > 4 && continue
    P, R = gen_pattern(crng, T; gen=r -> genA(r, _rand(r, 2)))
    ok = try check_value("antisymmetric", T, P, R, a_val, 48) catch e; show_case("check threw $(sprint(showerror, e))", T, P, R) end
    ok || (cfails[] += 1)
end
@test cfails[] == 0
foreach(x -> A_.remove_commutator!(x[2], x[3]), arelsA)

# ------------------------------------------------------------------ the string parser
# every notation parses to its slots: TeX groups, a lone index, staggered with *

pfails = Ref(0)
prng = _SysRng(0x0dd5_eed0_1234_5678 ⊻ parse(UInt64, get(ENV, "SYS_SEED", "0")))
for case in 1:300
    nm = _coin(prng, 0.3) ? "?" * string(_rand(prng, ['P', 'Q'])) : string(_rand(prng, ['A', 'B', 'C']))
    n = _rand(prng, 4)
    slots = [(_coin(prng, 0.6) ? "?" * string(_rand(prng, collect("xyzu"))) : string(_rand(prng, collect("ijkl"))),
              _coin(prng) ? upper : lower) for _ in 1:n]
    for staggered in (false, true)
        str = spec_string(prng, nm, slots; staggered)
        got = try Alakazam.parse_pattern2tensor(str) catch e; e end
        want = [(startswith(x[1], "?") ? x[1][2:end] : x[1], startswith(x[1], "?"), x[2]) for x in slots]
        have = got isa Exception ? nothing :
               [(i.name, i isa DummyPatternIndex, p) for (i, p) in inds_(only(terms_(got)))]
        if have != want || name_(only(terms_(got))) != nm
            println("  PARSE FAILED \"$str\": got ", got isa Exception ? sprint(showerror, got) : have, ", wanted ", want)
            pfails[] += 1
        end
    end
end
@test pfails[] == 0

A_.remove_commutator!(mk("V", [pool[Seps][1] => upper]), mk("X", [pool[Ssym][1] => upper]))
end

# a replacement's metric or δ takes the other level only over a symmetric metric (g^a_b = δ^a_b);
# over an antisymmetric one the term is left unmatched
let tS = IndexSet("rep_tw_sp", 2, lower, fermionic, EpsilonTensor), tV = IndexSet("rep_tw_v", 4, lower, Metric)
    tsame(x, y) = isZeroTens(simplify(TensorExpression(x) - TensorExpression(y)))
    tP(i) = Tensor("rtw_P", [i]); tQ(i) = Tensor("rtw_Q", [i])
    for (S, g) in ((tS, EpsilonTensor), (tV, Metric))
        ta, tb = Index(["rtw_a_" * S.name, "rtw_b_" * S.name], S)
        tw = DummyPatternIndex("rtw_w_" * S.name, S)
        e = tP(ta => upper)
        want = S === tS ? e : tQ(ta => upper)
        @test tsame(replace_pattern(e, tP(tw => lower), g([tw => lower, tb => lower]) * tQ(tb => upper)), want)
        @test tsame(replace_pattern(e, tP(tw => lower), KroneckerDelta([tw => lower, tb => upper]) * tQ(tb => lower)), want)
    end
    tc, td = Index(["rtw_c", "rtw_d"], tV)
    twa, twb = DummyPatternIndex(["rtw_wa", "rtw_wb"], tV)
    tf(i, j) = Tensor("rtw_f", [i, j], YoungTableau([2], [1, 2]))
    trace = tf(tc => upper, tc => lower)
    rule = (tf(twa => upper, twb => upper), Metric([twa => upper, twb => upper]) * Tensor("rtw_S"))
    @test tsame(hard_simplify(replace_pattern(trace, rule...)), 4 * Tensor("rtw_S"))
    @test tsame(hard_simplify(replace_pattern(pop_metric(TensorExpression(trace)), rule...)), 4 * Tensor("rtw_S"))
    # turned whole, a symmetric metric is its own lowered form
    @test tsame(replace_pattern(tf(tc => lower, td => lower), rule...), Metric([tc => lower, td => lower]) * Tensor("rtw_S"))
end
# a chain over ??A, as ∂^{?w}(∂_{?w}(??A)), matches the same operators level by level; another
# operator, or a coefficient between two, is not the chain
let cst = IndexSet("rep_oc_st", 6, upper), (cN, cM, cK, cL) = Index(["roc_N", "roc_M", "roc_K", "roc_L"], cst)
    cst.metric_type = nothing
    cx = Coordinate("rep_oc_x", cst)
    c∂(i, p, X) = PartialDerivative("roc_∂", X, cx, i => p)
    cD(i, p, X) = PartialDerivative("roc_D", X, cx, i => p)
    cφ, cψ = Tensor("roc_φ", cx), Tensor("roc_ψ", cx)
    cH = Tensor("roc_H", [cK => lower, cL => lower], cx)
    ca, cb, cc, cw = DummyPatternIndex(["roc_a", "roc_b", "roc_c", "roc_w"], cst)
    cA = Tensor("??A")
    box = c∂(cw, upper, c∂(cw, lower, cA))
    crp(e, p, r) = replace_pattern(TensorExpression(e), p, r)
    csame(a, b) = isZeroTens(simplify(TensorExpression(a) - TensorExpression(b)))
    @test isZeroTens(crp(c∂(cN, upper, c∂(cN, lower, cH)), box, 0))
    @test isZeroTens(crp(c∂(cN, upper, c∂(cN, lower, cφ)), box, 0))
    @test isZeroTens(crp(c∂(cN, upper, c∂(cM, lower, c∂(cK, lower, cφ))), c∂(ca, upper, c∂(cb, lower, c∂(cc, lower, cA))), 0))
    for e in (c∂(cN, upper, cD(cN, lower, cH)), c∂(cN, upper, cD(cN, lower, cφ)), c∂(cN, upper, 2 * c∂(cN, lower, cH)),
              c∂(cN, upper, c∂(cM, lower, cH)))
        @test csame(crp(e, box, 0), e)
    end
    @test csame(crp(c∂(cN, upper, c∂(cM, lower, cH)), c∂(ca, upper, c∂(cb, lower, c∂(cc, lower, cA))), 0),
                c∂(cN, upper, c∂(cM, lower, cH)))
    # the operand written back: in a product, and under the chain turned round
    cY = Tensor("roc_Y")
    @test csame(crp(c∂(cN, upper, c∂(cN, lower, cH * cψ)), box, cY * cA), cY * cH * cψ)
    @test csame(crp(c∂(cN, upper, c∂(cM, lower, cH)), c∂(ca, upper, c∂(cb, lower, cA)), c∂(cb, lower, c∂(ca, upper, cA))),
                c∂(cM, lower, c∂(cN, upper, cH)))
    # a chain over a named tensor matches only its own operators
    named = c∂(ca, upper, c∂(cb, lower, cφ))
    cX = Tensor("roc_X", [ca => upper, cb => lower])
    @test csame(crp(c∂(cN, upper, c∂(cM, lower, cφ)), named, cX), Tensor("roc_X", [cN => upper, cM => lower]))
    @test csame(crp(c∂(cN, upper, cD(cM, lower, cφ)), named, cX), c∂(cN, upper, cD(cM, lower, cφ)))
    # a one-level wildcard takes the rest of the chain as its operand, nested patterns theirs
    cW = Tensor("roc_W", [ca => lower])
    @test csame(crp(c∂(cN, lower, cD(cM, lower, cH)), c∂(ca, lower, cA), cW * cA), Tensor("roc_W", [cN => lower]) * cD(cM, lower, cH))
    @test csame(crp(c∂(cN, lower, c∂(cM, lower, cφ)), c∂(ca, lower, c∂(cb, lower, cA)), cD(ca, lower, c∂(cb, lower, cA))),
                cD(cN, lower, c∂(cM, lower, cφ)))
    # with a metric, the contracted pair at either level
    gst = IndexSet("rep_oc_g", 4, upper, Metric)
    gn, = Index(["roc_n"], gst)
    gy = Coordinate("rep_oc_y", gst)
    gu = DummyPatternIndex("roc_u", gst)
    g∂(i, p, X) = PartialDerivative("roc_∂g", X, gy, i => p)
    @test isZeroTens(crp(g∂(gn, lower, g∂(gn, upper, Tensor("roc_φg", gy))), g∂(gu, upper, g∂(gu, lower, cA)), 0))
end
