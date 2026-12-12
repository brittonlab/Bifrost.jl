"""
    _ReadOnlyVector(v::Vector)

A vector that can be read but not written. Indexing, iteration and every non-mutating
array function work as on `v`. Every write throws: `setindex!` a `PathReadOnlyError`
(defined with the path data it guards, in `geometry/path-geometry.jl`), and `push!`,
`resize!` and the other mutators a `MethodError`. `copy`, slicing and `map` return a new,
mutable `Vector`.

Holds `v` itself, not a copy, so `v` must be a vector nothing else refers to.
"""
struct _ReadOnlyVector{T} <: AbstractVector{T}
    _data::Vector{T}
end

Base.size(v::_ReadOnlyVector) = size(v._data)
Base.IndexStyle(::Type{<:_ReadOnlyVector}) = IndexLinear()
Base.@propagate_inbounds Base.getindex(v::_ReadOnlyVector, i::Int) = v._data[i]

# Base's fallback for an immutable struct allocates a list of its fields first.
Base.deepcopy_internal(v::_ReadOnlyVector, stackdict::IdDict) =
    _ReadOnlyVector(Base.deepcopy_internal(v._data, stackdict))
