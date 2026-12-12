"""
Shared `Base.show` formatting for high-value user-facing Bifrost structs.

Every struct that needs a friendlier REPL display owns its own `Base.show` method(s);
this file supplies only the generic layout/formatting mechanics those methods call, so
one implementation is shared without forcing every displayable struct through a second,
display-only abstract supertype (Julia's single inheritance already spends each struct's
supertype slot on its physics/domain type).

Structs whose compact form is right in every context (nested or top-level) define a
single `Base.show(io::IO, x)` method. Structs that nest another Bifrost struct, or hold
tensor/large-vector fields, additionally define `Base.show(io::IO,
::MIME"text/plain", x)` for a full multi-line display shown only when `x` is the value
explicitly typed at the REPL; that full display renders any nested Bifrost-struct field
with the field's own compact method, so nesting stays summarized one level deep
regardless of how deep the underlying tree goes.

These helpers never branch on the *value* of a possibly-`Particles` scalar, only on
`length`/`size`/`typeof`, so they are MCM-safe by construction; callers reduce an
uncertain scalar with `_bifrost_round` (or `_mcm_pmean` directly) before formatting it.
"""

"""
    _bifrost_round(x)

Ensemble mean of a possibly-`Particles` value, rounded to 6 significant digits for
display. Display-only: never affects stored precision.
"""
_bifrost_round(x) = round(_mcm_pmean(x); sigdigits = 6)

"""
    _bifrost_show_compact(io, typename, parts)

Print `typename(parts[1], parts[2], ...)`. `parts` are already-formatted strings or
values with a reasonable `print` method.
"""
function _bifrost_show_compact(io::IO, typename::AbstractString, parts)
    print(io, typename, "(")
    for (i, p) in enumerate(parts)
        i > 1 && print(io, ", ")
        print(io, p)
    end
    print(io, ")")
end

"""
    _bifrost_show_full(io, typename, rows)

Print `typename:` followed by one `  label = value` line per `(label, value)` pair in
`rows`.
"""
function _bifrost_show_full(io::IO, typename::AbstractString, rows)
    print(io, typename, ":")
    for (label, value) in rows
        print(io, "\n  ", label, " = ", value)
    end
end

"""
    _bifrost_plural(n, noun) -> String

`"1 segment"` / `"3 segments"` — pluralize `noun` for a compact element count.
"""
_bifrost_plural(n::Integer, noun::AbstractString) =
    n == 1 ? string(n, " ", noun) : string(n, " ", noun, "s")

"""
    _bifrost_describe_vector(v) -> String

One-line description of a vector field too long to print element-by-element, e.g.
`"256-element Vector{Float64}"`.
"""
_bifrost_describe_vector(v::AbstractVector) = string(length(v), "-element ", typeof(v))

"""
    _bifrost_describe_matrix(m) -> String

One-line description of a matrix field, e.g. `"6×3 Matrix{Float64}"`, in place of
dumping its entries.
"""
_bifrost_describe_matrix(m::AbstractMatrix) = string(join(size(m), "×"), " ", typeof(m))

"""
    _bifrost_list_compact([io,] v; limit = 8) -> String

Render up to `limit` elements of `v` via their own compact `show`, comma-separated;
beyond `limit`, append `"… (+K more)"` instead of continuing to enumerate. Used for
`segments`-style fields so a normal-sized build prints in full while a pathologically
large one stays bounded.

The `io` form propagates any `IOContext` properties on `io` (e.g. a meta-dedup registry,
see `_BifrostMetaRegistry`) into each element's own `show` call; the no-`io` form is a
context-free convenience for use outside a `Base.show` method body.
"""
function _bifrost_list_compact(io::IO, v::AbstractVector; limit::Int = 8)
    isempty(v) && return "none"
    buf = IOBuffer()
    ioc = IOContext(buf, io)
    n = length(v)
    for (i, x) in enumerate(v)
        if i > limit
            print(buf, " … (+", n - limit, " more)")
            break
        end
        i > 1 && print(buf, ", ")
        show(ioc, x)
    end
    return String(take!(buf))
end

_bifrost_list_compact(v::AbstractVector; limit::Int = 8) =
    _bifrost_list_compact(devnull, v; limit = limit)

"""
    _BifrostMetaRegistry

Dedup table for per-segment meta (excluding `Nickname`, which is always shown inline)
collected while a container (e.g. `PathBuilder`) itemizes many segments in its full
display. Segments whose *rendered* meta text is identical share one symbolic key
(`meta1`, `meta2`, ...) instead of repeating the same text once per segment;
`_bifrost_show_meta_registry` prints the accumulated `key => text` lookup table once, at
the end of the display.
"""
mutable struct _BifrostMetaRegistry
    keys::Dict{String,Symbol}
    order::Vector{Pair{Symbol,String}}
end
_BifrostMetaRegistry() = _BifrostMetaRegistry(Dict{String,Symbol}(), Pair{Symbol,String}[])

"""
    _bifrost_meta_key!(reg, rendered) -> Symbol

Look up (or assign, on first sight) the symbolic key for the already-rendered meta text
`rendered` in `reg`.
"""
function _bifrost_meta_key!(reg::_BifrostMetaRegistry, rendered::AbstractString)
    haskey(reg.keys, rendered) && return reg.keys[rendered]
    key = Symbol("meta", length(reg.order) + 1)
    reg.keys[rendered] = key
    push!(reg.order, key => rendered)
    return key
end

"""
    _bifrost_show_meta_registry(io, reg)

Print the accumulated `key => text` lookup table, if `reg` collected any entries;
prints nothing when `reg` is empty.
"""
function _bifrost_show_meta_registry(io::IO, reg::_BifrostMetaRegistry)
    isempty(reg.order) && return
    print(io, "\n  meta key:")
    for (key, rendered) in reg.order
        print(io, "\n    ", key, " => ", rendered)
    end
end
