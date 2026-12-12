"""
Lane-major ensemble values for the solver.

An ensemble integration advances every lane — one scalar realization of an uncertain
model — through one shared adaptive step sequence (docs/src/solve-workflow.md).
While the solver runs, `_Lanes` holds the lanes' values side by side, one plain
value per lane (a static 2×2 Jones matrix, or a `Float64` error), so each lane's
arithmetic is the scalar solver's own and an operation allocates one vector rather
than one per matrix entry. The solver's kernels map over the lanes, and the step
controller reduces across them with `_mcm_pmax`, as it reduces an MCM `Particles`
value. The results layer turns the final lanes into `Particles` entries
([`_lanes_particles`](@ref)).
"""
struct _Lanes{T}
    v::Vector{T}
end

Base.length(x::_Lanes) = length(x.v)
Base.copy(x::_Lanes) = _Lanes(copy(x.v))

# The worst lane, as `_mcm_pmax` reduces a `Particles` value to its largest particle.
_mcm_pmax(x::_Lanes{<:Real}) = Float64(maximum(x.v))

"""
    _lanes_particles(x::_Lanes{<:SMatrix{2,2}}) -> Matrix{Complex{Particles}}

The 2×2 matrix whose entry `k` carries lane `j`'s entry `k` as particle `j`, in lane
order, so joint particle alignment is the lane order.
"""
function _lanes_particles(x::_Lanes{<:SMatrix{2,2}})
    entry(k) = complex(Particles([real(m[k]) for m in x.v]),
                       Particles([imag(m[k]) for m in x.v]))
    return [entry(1) entry(3); entry(2) entry(4)]
end
