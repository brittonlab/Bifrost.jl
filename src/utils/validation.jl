"""
Layer-agnostic validation vocabulary shared across the material,
cross-section, and fiber layers.
"""

"""
    UnsupportedPropertyError(property, owner)

Thrown when `property` (e.g. `"cte"`) is intentionally not modeled for
`owner` (a human-readable name such as `"fluorine-doped silica"`).

This is distinct from a `MethodError`: the property is a deliberate omission
from the model — either physically absent or not yet implemented — not an
accidental dispatch failure. Callers may catch it by type to degrade
gracefully rather than string-matching an error message.
"""
struct UnsupportedPropertyError <: Exception
    property::String
    owner::String
end

Base.showerror(io::IO, e::UnsupportedPropertyError) =
    print(io, "UnsupportedPropertyError: ", e.property,
          " is not defined for ", e.owner, " in the current model")

"""
    NotComputedError(field, available)

Stored in a result field when that quantity was not requested or computed.
"""
struct NotComputedError <: Exception
    field::Symbol
    available::Tuple{Vararg{Symbol}}
end

Base.showerror(io::IO, e::NotComputedError) =
    print(io, e.field, " was not computed; available quantities: ", e.available)

"""
    BudgetNotMetError

Output convergence could not be established within the requested limits.
The fields record the affected quantity, budget, last estimate if available,
stage, location, sample index, run count and cap, and the error that stopped
refinement, if any (`cause`; a `FiberStepUnderflowError` names the segment where the
step size underflowed).
"""
struct BudgetNotMetError <: Exception
    quantity::Symbol
    budget::Float64
    estimate::Union{Nothing,Float64}
    stage::Symbol
    location::Union{Symbol,Int}
    sample_index::Union{Nothing,Int}
    runs::Int
    max_runs::Int
    cause::Union{Nothing,Exception}
end

BudgetNotMetError(quantity, budget, estimate, stage, location, sample_index, runs,
                  max_runs) =
    BudgetNotMetError(quantity, budget, estimate, stage, location, sample_index, runs,
                      max_runs, nothing)

function Base.showerror(io::IO, e::BudgetNotMetError)
    print(io, "output budget for ", e.quantity, " could not be established at ",
          e.location, "; budget=", e.budget, ", estimate=", e.estimate,
          ", stage=", e.stage, ", sample=", e.sample_index,
          ", runs=", e.runs, "/", e.max_runs)
    if e.cause !== nothing
        print(io, "; caused by: ")
        showerror(io, e.cause)
    end
end

"""
    ValidRange(lo, hi, name)

Closed interval `[lo, hi]` bounding the domain over which a physical model is
valid, for a quantity labelled `name` (used only in error messages).
"""
struct ValidRange
    lo::Float64
    hi::Float64
    name::String
end

"""
    _check_range(value, range::ValidRange) -> value
    _check_range(values::NamedTuple, ranges::NamedTuple) -> nothing

Validate `value` against `range`. The original `value` is returned unchanged.
"""
function _check_range(value, r::ValidRange)
    _mcm_allfinite(value) && r.lo <= _mcm_pmin(value) && _mcm_pmax(value) <= r.hi ||
        throw(ArgumentError("$(r.name) = $(value) outside [$(r.lo), $(r.hi)]"))
    return value
end

_check_range(values::NamedTuple, ranges::NamedTuple) =
    foreach(k -> _check_range(getfield(values, k), getfield(ranges, k)), keys(ranges))
