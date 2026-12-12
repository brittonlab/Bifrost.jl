"""
path-geometry-meta.jl

Concrete `AbstractMeta` subtypes for per-segment annotations.
`path-geometry.jl` defines only the abstract slot (`AbstractMeta`) and the
`meta` fields; the concrete vocabulary lives here.

## Vocabulary

- `Nickname(label)` — a human-readable label for the segment (used by plotting
  helpers).
- `MetaAdd(symbol, distribution)` — an **additive** meta annotation:
  consumers apply `baseline + sample` (e.g. `length = length₀ + Δℓ`).
- `MetaMul(symbol, distribution)` — a **multiplicative** meta annotation:
  consumers apply `baseline * sample` (direct scale factor, so e.g.
  `MetaMul(:length, 0.5)` halves `length`; `MetaMul(:length, -0.4)` flips the
  sign and shortens).

`symbol` is a `Symbol` (e.g. `:length`). The payload is any object a consumer
knows how to apply — a plain scalar, `Particles`, `Distributions.*`, or another
distribution-like value. The additive vs. multiplicative distinction is encoded
in the type itself, so consumers dispatch on it rather than looking up a mode
table.

This file contains no sampling or interpretation logic — that belongs with
whichever layer acts on the annotation.

## Deferred interpretation of foreign meta

Segments may carry meta this layer does not interpret. The geometry
layer stores all meta verbatim and acts only on what pertains to its own geometry:
`Nickname` and `MetaAdd`/`MetaMul` whose symbol names one of a
segment's own fields. Any other annotation is carried through inertly — its
meaning is defined and applied by a consuming layer, never here.
"""

# `AbstractMeta` is defined in path-geometry.jl, which includes this file. When
# loaded as part of the Bifrost package, path-geometry.jl is already in scope.

"""
    Nickname(label)

Attach a human-readable label to a path segment.

Plotting and demo code use this metadata for display labels. The geometry
builder stores it in the `meta` bag and otherwise leaves interpretation to
consuming layers.
"""
struct Nickname <: AbstractMeta
    label::String
end

"""
    MetaAdd(symbol, distribution)

Attach an additive meta annotation to `symbol`, a `Symbol` or a string.

Consumers combine matching entries as `baseline * product(mul) + sum(add)`;
`MetaAdd` contributes to the additive sum. The payload may be any object the
consumer knows how to apply, including a plain scalar, `Particles`, or another
distribution-like value.

A `MetaAdd(:T_K, …)` or `MetaAdd(:tension, …)` on any segment, even with a value of
zero, gives every [`jumpto!`](@ref) and [`labframe!`](@ref) connector in the path an
expansion joint, which lengthens it: 0.0236 m at the default bend radius and joint
angle. See [Keep a connector's length under strain](@ref connector-strain).
"""
struct MetaAdd{D} <: AbstractMeta
    symbol::Symbol
    distribution::D
end

MetaAdd(symbol::AbstractString, distribution) = MetaAdd(Symbol(symbol), distribution)

"""
    MetaMul(symbol, distribution)

Attach a multiplicative meta annotation to `symbol`, a `Symbol` or a string.

Consumers combine matching entries as `baseline * product(mul) + sum(add)`;
`MetaMul` contributes a direct scale factor to the multiplicative product. The
payload may be any object the consumer knows how to apply, including a plain
scalar, `Particles`, or another distribution-like value.
"""
struct MetaMul{D} <: AbstractMeta
    symbol::Symbol
    distribution::D
end

MetaMul(symbol::AbstractString, distribution) = MetaMul(Symbol(symbol), distribution)

"""
    segment_nickname(seg) → Union{Nothing,String}

Return the first `Nickname` label attached to `seg` via its meta vector, or
`nothing` if none is present.
"""
segment_nickname(seg) = _nickname(segment_meta(seg))

# The first `Nickname` label in a meta vector, or `nothing`.
function _nickname(meta)
    for m in meta
        m isa Nickname && return m.label
    end
    return nothing
end

"""
    meta_combine(baseline, meta_or_seg, sym) → perturbed

Combine every `MetaMul(sym, d)` and `MetaAdd(sym, d)` in a meta vector (or on a
segment, via its `meta`) and apply them to `baseline` in a uniform order, for `sym` a
`Symbol` or a string:

    perturbed = baseline * Π(d_mul) + Σ d_add

All multiplicative factors are applied first (as direct scale factors), then
all additive offsets are summed on top. Non-matching-symbol entries are
ignored. When no matching entries are present, `baseline` is returned
unchanged (same object, no arithmetic performed).

Accepts either a meta vector or any segment with a `meta` field. Intended as the shared
composition helper that consumers call so every layer applies MCM perturbations the same
way.
"""
function meta_combine(baseline, meta::AbstractVector{<:AbstractMeta}, sym::Symbol)
    mul = nothing
    add = nothing
    for m in meta
        if m isa MetaMul && m.symbol === sym
            mul = isnothing(mul) ? m.distribution : mul * m.distribution
        elseif m isa MetaAdd && m.symbol === sym
            add = isnothing(add) ? m.distribution : add + m.distribution
        end
    end
    isnothing(mul) && isnothing(add) && return baseline
    scaled = isnothing(mul) ? baseline : baseline * mul
    return isnothing(add) ? scaled : scaled + add
end

meta_combine(baseline, seg, sym::Symbol) = meta_combine(baseline, segment_meta(seg), sym)
meta_combine(baseline, meta_or_seg, sym::AbstractString) =
    meta_combine(baseline, meta_or_seg, Symbol(sym))

"""
    _meta_without(meta_or_seg, sym::Symbol) -> Vector{AbstractMeta}

Return a fresh meta vector (copied from a meta vector or a segment's `meta`) with
every `MetaAdd(sym, …)` and `MetaMul(sym, …)` removed. Other meta (including MCM
entries for different symbols) is preserved in order. Generic: it names no specific
symbol, so a consuming layer can use it to strip an annotation it has just
interpreted without the geometry layer knowing what that symbol means.
"""
function _meta_without(meta::AbstractVector{<:AbstractMeta}, sym::Symbol)
    out = AbstractMeta[]
    for m in meta
        ((m isa MetaAdd || m isa MetaMul) && m.symbol === sym) && continue
        push!(out, m)
    end
    return out
end

_meta_without(seg, sym::Symbol) = _meta_without(segment_meta(seg), sym)
