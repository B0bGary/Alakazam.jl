##############################################################################################
# Registry of named objects: public constructors enter what they make under its name, so readers
# (patterns, LaTeX, Cadabra) give back the object meant. Variants by kind, slot sets, levels (no
# metric) and coordinates; a remake replaces its variant. Lock-free reads: tables swapped whole
##############################################################################################

"""
    RegisteredObject

One way a name is used, as [`registered`](@ref) lists it: its `kind`, slot `sets` (an operator's
own), `coords` (a derivative's), the `uid` of its data, and the `object` as made.
"""
struct RegisteredObject
    kind::DataType
    sets::Vector{IndexSet}
    coords::Vector{Coordinate}
    uid::UInt64
    object::TensorSuperType
end

mutable struct _ObjectRegistry
    @atomic table::Dict{String,Vector{RegisteredObject}}   #the variants by name
    @atomic keys::Dict{UInt64,Nothing}                       #what is registered: kind, slots, coordinates and uid
end
const OBJECT_REGISTRY = _ObjectRegistry(Dict{String,Vector{RegisteredObject}}(), Dict{UInt64,Nothing}())
const _REGISTRY_LOCK = ReentrantLock()

"""Empty the registry of named objects (Alakazam does at load)."""
function _reset_registry!()
    lock(_REGISTRY_LOCK) do
        @atomic OBJECT_REGISTRY.table = Dict{String,Vector{RegisteredObject}}()
        @atomic OBJECT_REGISTRY.keys = Dict{UInt64,Nothing}()
    end
    return nothing
end

# own slots: an operator's own indices, a tensor's all
_own_slots(t) = t isa OperatorSuperType ? op_indices(t) : indices(t)
# slot levels on sets without a metric (part of the variant), else nothing; all nothing for a δ,
# metric or ϵ (`_levels_ok`)
_registry_levels(t) = Union{IndexPosition,Nothing}[!_keeps_levels(t) && i.index_set.metric_type === nothing ? p : nothing
                                                   for (i, p) in _own_slots(t)]
# does `want` have variant v's levels on sets without a metric? (wildcards, δ, metric, ϵ: any)
function _levels_fit(v, want)
    _keeps_levels(v) && return true
    have = _own_slots(v)
    length(have) == length(want) || return false
    for k in eachindex(have)
        i = have[k][1]
        i isa Index && i.index_set.metric_type === nothing && have[k][2] != want[k][2] && return false
    end
    return true
end
# does a symmetry of v tie slots `want` puts at two levels, without a metric? (H_{(MN)} as H_M^N)
function _links_levels(v, want)
    have = _own_slots(v)
    for tab in _registry_data(v).tableaux
        level = nothing
        for row in tab.tableau, s in row
            (s <= length(have) && s <= length(want)) || continue
            i = have[s][1]
            (i isa Index && i.index_set.metric_type === nothing) || continue
            level === nothing ? (level = want[s][2]) : (level == want[s][2] || return true)
        end
    end
    return false
end
# the variant at other levels to read a name as: one each other is alike to or defers to (a plain
# one its symmetry would tie across levels); nothing where they disagree
function _other_levels_pick(others)
    for c in others
        all(d -> d === c || (d.kind === c.kind && d.uid == c.uid) ||
                 (isempty(_registry_data(d.object).tableaux) && _links_levels(c.object, _own_slots(d.object))),
            others) && return c.object
    end
    return nothing
end
# a derivative's coordinates, else none
_registry_coords(t) = t isa DerivativeSuperType ? coord(t) : Coordinate[]
# own data (an operator's, not its operand's); raw fields, as objects are made while loading,
# before the accessors are defined
function _registry_data(t)
    d = getfield(t, :data)
    return d isa TensorData ? d : d.operator_data
end
_registry_uid(t) = _registry_data(t).uid
_registry_name(t) = getfield(t, :data).name

# key: kind, slot sets (and levels, without a metric), coordinates, uid; 0 (never registered) for
# patterns and labelled objects (k_1 would replace k)
function _registry_key(t)::UInt64
    nameof(typeof(t)) === :DummyPatternTensor && return UInt64(0)
    startswith(_registry_name(t), '?') && return UInt64(0)
    isempty(_registry_data(t).labels) || return UInt64(0)
    h = hash(typeof(t))
    levels = !_keeps_levels(t)                   #a δ, metric or ϵ is one variant at either level
    for (i, p) in _own_slots(t)
        i isa Index || return UInt64(0)
        h = hash(objectid(i.index_set), h)
        levels && i.index_set.metric_type === nothing && (h = hash(p == upper, h))
    end
    for c in _registry_coords(t)
        h = hash(objectid(c), h)
    end
    return hash(_registry_uid(t), h)
end

# is x the variant t is a form of? (kind, slot sets, coordinates, levels without a metric)
_same_variant(x, t) = x.kind === typeof(t) && x.sets == IndexSet[i.index_set for (i, _) in _own_slots(t)] &&
                      x.coords == _registry_coords(t) && _registry_levels(x.object) == _registry_levels(t)

"""Enter `t` in the registry of named objects under its name, replacing the variant it is another
form of. Returns `t`. The public constructors call it; making an object registered already costs a
hash and a lookup."""
function _register!(t)
    k = _registry_key(t)
    (k == 0 || haskey(@atomic(OBJECT_REGISTRY.keys), k)) && return t
    _register_new!(t, k)
    return t
end

# enter `t`, read from markup, unless the variant in its place says more: a symmetry, or coordinates
function _register_read!(t)
    says_more(v) = !isempty(v.tableaux) || (isempty(_registry_data(t).tableaux) && !isempty(v.function_of) &&
                                            isempty(_registry_data(t).function_of))
    _registry_key(t) == 0 && return t
    vs = get(@atomic(OBJECT_REGISTRY.table), _registry_name(t), RegisteredObject[])
    return any(v -> _same_variant(v, t) && says_more(_registry_data(v.object)), vs) ? t : _register!(t)
end

@noinline function _register_new!(t, k::UInt64)
    lock(_REGISTRY_LOCK) do
        keys = @atomic OBJECT_REGISTRY.keys
        haskey(keys, k) && return
        sets = IndexSet[i.index_set for (i, _) in _own_slots(t)]
        coords = copy(_registry_coords(t))
        e = RegisteredObject(typeof(t), sets, coords, _registry_uid(t), copy(t))
        table = copy(@atomic OBJECT_REGISTRY.table)
        newkeys = copy(keys)
        nm = _registry_name(t)
        variants = RegisteredObject[]
        for x in get(table, nm, RegisteredObject[])
            if _same_variant(x, t)
                delete!(newkeys, _registry_key(x.object))       #the same variant with other properties: replaced
            else
                push!(variants, x)
            end
        end
        push!(variants, e)
        table[nm] = variants
        newkeys[k] = nothing
        @atomic OBJECT_REGISTRY.table = table
        @atomic OBJECT_REGISTRY.keys = newkeys
    end
    return nothing
end

"""
    registered(name) -> Vector{RegisteredObject}
    registered() -> Vector{RegisteredObject}

The objects made under `name` (all, without a name), one per variant: kind, slot sets, levels on a
set without a metric, coordinates. `R_{abcd}`, `R_{ab}` and `R` are three; each is the last made.
Public constructors enter what they make, so readers give back the object meant.
"""
registered(nm::AbstractString) = copy(get(@atomic(OBJECT_REGISTRY.table), _mark_first(String(nm)), RegisteredObject[]))
registered() = reduce(vcat, values(@atomic(OBJECT_REGISTRY.table)); init=RegisteredObject[])

"""
The variant of `name` that fits, or nothing; several: one operator's first, else a `strict` error.
"""
function _registered_object(nm::AbstractString; nslots=nothing, sets=nothing, coords=nothing, kind=nothing,
                            slots=nothing, strict::Bool=true)
    vs = get(@atomic(OBJECT_REGISTRY.table), _mark_first(String(nm)), nothing)
    vs === nothing && return nothing
    found = nothing
    count = 0
    alike = true                                 #whether every fit so far is one operator with the first
    others = nothing                             #the fits at other levels, made where the first is found
    for v in vs
        nslots === nothing || length(v.sets) == nslots || continue
        if sets !== nothing
            length(sets) == length(v.sets) || continue
            all(k -> sets[k] === nothing || sets[k] === v.sets[k], eachindex(sets)) || continue
        end
        coords === nothing || v.coords == coords || continue
        kind === nothing || v.kind <: kind || continue
        (slots === nothing || !_keeps_levels(v.object) || _levels_ok(v.object, slots)) || continue
        # the variant at the levels asked; others only if none (H_{(MN)} lends to H^{MN}, not H_M^N)
        if slots !== nothing && !_levels_fit(v.object, slots)
            _links_levels(v.object, slots) || push!(others === nothing ? (others = RegisteredObject[]) : others, v)
            continue
        end
        if found === nothing
            found = v
        else
            alike &= v.object isa OperatorSuperType && _same_identity(found.object, v.object)
        end
        count += 1
    end
    count > 1 && alike && return found.object
    count > 1 && !strict && return nothing
    count > 1 && throw(ArgumentError("`$nm` names $count objects that fit: " *
        join(("$(v.kind) on $(isempty(v.sets) ? "no slots" : join((s.name for s in v.sets), ", "))" *
              (isempty(v.coords) ? "" : " along $(join((c.name for c in v.coords), ", "))") for v in vs), "; ") *
        ". Give the index sets or coordinates that tell them apart"))
    found === nothing && others !== nothing && return _other_levels_pick(others)
    return found === nothing ? nothing : found.object
end
