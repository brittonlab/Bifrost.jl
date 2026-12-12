"""
Shared Monte-Carlo-Measurements (MCM) reduction helpers.

These collapse a possibly-`Particles` quantity to a scalar *explicitly* at the
few points where one decision must be made for the whole ensemble (a step size,
a breakpoint grid, a term-suppression guard, an input-validation bound). 

The reducer is chosen per site (see the Developing docs):

- `_mcm_pmean` — mean; geometric routing and centered-domain summaries.
- `_mcm_pmax`  — worst (largest) particle as a `Float64`; adaptive step control
  and uniform branch selection.
- `_mcm_pmin`  — smallest particle; hard lower-bound validation that must hold
  for every realization.
- `_mcm_iszero_all` / `_mcm_allfinite` — all-particle term and finiteness guards.
- `_mcm_is_particles` — predicate identifying MCM ensemble values.
"""

const _AbstractParticles = Union{Particles,StaticParticles}

"""
    _mcm_is_particles(x) -> Bool

`true` for `Particles`/`StaticParticles` ensemble values, `false` otherwise.
"""
_mcm_is_particles(::_AbstractParticles) = true
_mcm_is_particles(_) = false

"""
    _mcm_pmean(x)

Ensemble mean of a possibly-`Particles` value (the value itself for plain reals).
Used where a single nominal value must represent the ensemble — geometric
routing (segment lookup, breakpoint grid) and centered-domain summaries.
"""
_mcm_pmean(x::_AbstractParticles) = pmean(x)
_mcm_pmean(x) = x
# Complex values nominalize component-wise, so an uncertain complex matrix can be
# reduced to a representative `ComplexF64` before a non-MCM operation (`eigen`).
_mcm_pmean(z::Complex) = complex(_mcm_pmean(real(z)), _mcm_pmean(imag(z)))

"""
    _mcm_pmin(x)

Smallest particle of a possibly-`Particles` value (the value itself for plain
reals). Used for hard lower bounds that must hold for *every* realization, e.g. a
positive length or bend radius.
"""
_mcm_pmin(x::_AbstractParticles) = pminimum(x)
_mcm_pmin(x) = x

"""
    _mcm_pmax(x) -> Float64

Largest particle of a possibly-`Particles` value, as a `Float64` (plain reals are
converted directly). Used for adaptive step control and uniform branch selection,
where one conservative decision must bound the whole ensemble, and for hard upper
bounds that must hold for every realization.
"""
_mcm_pmax(x::_AbstractParticles) = Float64(pmaximum(x))
_mcm_pmax(x) = Float64(x)

"""
    _mcm_iszero_all(x) -> Bool

`true` only when `x` vanishes for *every* particle (simply `iszero` for plain
reals). Birefringence term guards use this instead of `== zero` so a zero-mean
but nonzero-variance input (e.g. a signed twist rate centered on zero) is never
silently collapsed to a scalar zero; a term is skipped only when it truly
vanishes across the whole ensemble.
"""
_mcm_iszero_all(x::_AbstractParticles) = all(iszero, x.particles)
_mcm_iszero_all(x) = iszero(x)

"""
    _mcm_allfinite(x) -> Bool

`true` only when `x` is finite for *every* particle (simply `isfinite` for plain
reals). Used by input validation so an uncertain quantity with any non-finite
realization is rejected explicitly.
"""
_mcm_allfinite(x::_AbstractParticles) = all(isfinite, x.particles)
_mcm_allfinite(x) = isfinite(x)

"""
    _mcm_nparticles(x) -> Int

Number of particles carried by an ensemble value. Companion of
[`_mcm_is_particles`](@ref); callers guard with that predicate first.
"""
_mcm_nparticles(x::_AbstractParticles) = length(x.particles)

"""
    _SiteKey

One step of the particle-site walk's position: a field name, an element index, a
dictionary key wrapped in `Some`, or the root label. Stored inline in the position stack,
so pushing one allocates nothing.
"""
struct _SiteKey
    name::Symbol   # a field name, or `Symbol("")`
    index::Int     # an element index, or 0
    other::Any     # the root label, a dictionary key in `Some`, or `nothing`
end
_SiteKey(name::Symbol) = _SiteKey(name, 0, nothing)
_SiteKey(index::Int) = _SiteKey(Symbol(""), index, nothing)
_SiteKey(other) = _SiteKey(Symbol(""), 0, other)

"""
    _mcm_holds_no_particles(T::Type) -> Bool

`true` when no value of type `T` can hold a `Particles` value: a plain float, integer,
string, symbol, character or `nothing`; a `Complex` of a plain type; an array, static
arrays included, whose element type is one of these; or a concrete tuple of them. Decided
from the type alone, so the particle-site walk skips such a value without reading it.
"""
_mcm_holds_no_particles(::Type{Union{}}) = true
_mcm_holds_no_particles(::Type{<:Union{AbstractFloat,Integer,Nothing,Symbol,
                                       AbstractString,Char}}) = true
_mcm_holds_no_particles(::Type{Complex{T}}) where {T} = _mcm_holds_no_particles(T)
_mcm_holds_no_particles(::Type{<:AbstractArray{T}}) where {T} = _mcm_holds_no_particles(T)
_mcm_holds_no_particles(::Type{T}) where {T<:Tuple} =
    isconcretetype(T) && all(_mcm_holds_no_particles, fieldtypes(T))
_mcm_holds_no_particles(::Type) = false

"""
    _mcm_fields_sites!(sites, x, position)

The particle-site walk over the fields of a struct, or the elements of a tuple, `x`. The
loop is unrolled per type, so each field is read at a compile-time index with its declared
type, and a field whose type cannot hold `Particles` is skipped unread.
"""
@generated function _mcm_fields_sites!(sites::Vector{Pair{String,Int}}, x::T,
                                       position::Vector{_SiteKey}) where {T}
    body = Expr(:block, :(push!(position, _SiteKey(0))))
    for k in 1:fieldcount(T)
        _mcm_holds_no_particles(fieldtype(T, k)) && continue
        key = T <: Tuple ? k : QuoteNode(fieldname(T, k))
        push!(body.args, :(position[end] = _SiteKey($key)),
              :(_mcm_particle_sites!(sites, getfield(x, $k), position)))
    end
    push!(body.args, :(pop!(position)), :(return sites))
    return body
end

"""
    _mcm_particle_sites(x, label) -> Vector{Pair{String,Int}}
    _mcm_particle_sites!(sites, x, position)

Recursively locate every `Particles`/`StaticParticles` value reachable inside `x`,
returning `label-path => particle-count` pairs (e.g. `"segments[2].radius" => 200`).

The walk carries its position as a stack of `_SiteKey`s, `position`, whose first
entry is the label of `x`. It builds the label string only at a `Particles` value, and it
reads each field and tuple element at a compile-time index, so scanning a model that holds
none allocates nothing per node. A value whose type cannot hold `Particles` (see
`_mcm_holds_no_particles`) is skipped unread. A method for a type the walk must
treat specially pushes and pops a key around each recursive call, or hands the value to
`_mcm_fields_sites!`.

`Function` values are inert leaves. A model holds no callable: its spin is a constant or
the named sinusoid, a struct whose parameters the walk visits as fields.
"""
function _mcm_particle_sites!(sites::Vector{Pair{String,Int}}, x,
                              position::Vector{_SiteKey})
    if x isa _AbstractParticles
        label = IOBuffer()
        for key in position
            if key.other isa Some
                print(label, "[", something(key.other), "]")
            elseif key.other !== nothing
                print(label, key.other)
            elseif key.name === Symbol("")
                print(label, "[", key.index, "]")
            else
                print(label, ".", key.name)
            end
        end
        push!(sites, String(take!(label)) => _mcm_nparticles(x))
    elseif _mcm_holds_no_particles(typeof(x))
        # Its type rules out `Particles`.
    elseif x isa Complex
        push!(position, _SiteKey(:re))
        _mcm_particle_sites!(sites, real(x), position)
        position[end] = _SiteKey(:im)
        _mcm_particle_sites!(sites, imag(x), position)
        pop!(position)
    elseif x isa Union{Number, Missing, AbstractString, Symbol, Char, Function, Type,
                       Module}
        # Scalar or inert leaf.
    elseif x isa Tuple
        _mcm_fields_sites!(sites, x, position)
    elseif x isa AbstractArray
        push!(position, _SiteKey(0))
        for k in eachindex(x)
            position[end] = _SiteKey(k)
            _mcm_particle_sites!(sites, x[k], position)
        end
        pop!(position)
    elseif x isa AbstractDict
        push!(position, _SiteKey(0))
        for (k, v) in x
            position[end] = _SiteKey(Some(k))
            _mcm_particle_sites!(sites, v, position)
        end
        pop!(position)
    elseif isstructtype(typeof(x))
        _mcm_fields_sites!(sites, x, position)
    end
    return sites
end

_mcm_particle_sites(x, label::String) =
    _mcm_particle_sites!(Pair{String,Int}[], x, [_SiteKey(label)])
