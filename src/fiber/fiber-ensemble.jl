# Ensemble generators stacked from per-lane scalar fibers.
#
# One lane = one fully scalar realization of an uncertain model, built by the
# ordinary machinery (`Fiber(scalarize(model, j))`). The functions here stack the
# lanes' existing scalar generator closures into one closure on the nominal reference
# grid, per docs/src/solve-workflow.md: route `u` on the nominal grid, remap into each
# lane's own reference axis, and scale by the lane's reference-to-physical stretch.
# The solver takes the lanes side by side (`_Lanes`, lane-major); the same values
# stacked entrywise as `Particles` are the reference view. They contain no physics of
# their own — lane j's value is lane j's own generator, evaluated in lane j's own
# built geometry (frames, Bishop transport, phases, connector shapes). The
# stacked integration preserves lane correspondence and remains numerical.

"""
    ConnectorReferenceLengthError

A zero-length nominal connector cannot represent a positive-length sample on
its reference grid. The fields identify the sample, connector row, and lengths.
"""
struct ConnectorReferenceLengthError <: Exception
    sample_index::Int
    connector_index::Int
    reference_length::Float64
    sample_length::Float64
end

function Base.showerror(io::IO, err::ConnectorReferenceLengthError)
    print(io, "sample ", err.sample_index, ", connector ", err.connector_index,
          ": reference length ", err.reference_length, " m cannot represent sample length ",
          err.sample_length, " m")
end

_connector_segment(seg) = seg isa Union{_ArcConnector,_EmptyLabConnector}
_segment_kind(seg) = Base.typename(typeof(seg)).wrapper

"""
    _ensemble_lane_tables(lanes, nominal) -> (grid, lane_paths)

The `nominal` fiber's built path (the shared reference grid) and every lane fiber's
built `Path`, index-aligned by segment-table row: row `c` of `lane_paths[j]` is lane
`j`'s realization of the same authored segment as row `c` of `grid`. Throws when a
lane's row count differs from the grid's — impossible for lanes scalarized from one
authored model (uncertainty never changes the authored topology), so a mismatch means
the inputs are not realizations of the same model.
"""
function _ensemble_lane_tables(lanes::Vector{<:Fiber}, nominal::Fiber)
    grid = nominal.path
    lane_paths = Path[f.path for f in lanes]
    for (j, lp) in pairs(lane_paths)
        length(lp.seg) == length(grid.seg) || throw(ArgumentError(
            "ensemble lanes: lane $j carries $(length(lp.seg)) segment-table rows " *
            "but the nominal grid has $(length(grid.seg)); every lane must be a " *
            "scalar realization of the same authored model."))
        for c in eachindex(grid.seg)
            reference = grid.seg[c].segment
            sample = lp.seg[c].segment
            if grid.L0[c] == 0.0 && lp.L0[c] > 0.0 && _connector_segment(reference)
                throw(ConnectorReferenceLengthError(j, c, grid.L0[c], lp.L0[c]))
            end
            same_kind = _segment_kind(reference) === _segment_kind(sample) ||
                        (_connector_segment(reference) && _connector_segment(sample))
            same_kind || throw(ArgumentError(
                "ensemble lanes: sample $j segment $c has incompatible topology"))
        end
    end
    return grid, lane_paths
end

# Merge every retained sample's discontinuities and spin quarter periods on the nominal
# reference grid, using the same segment-wise map as the lane generators, with the
# nominal's resolution limits. Resolution limits from the nominal alone keep the count
# independent of the number of lanes.
function _ensemble_feature_breakpoints(lanes::Vector{<:Fiber}, nominal::Fiber)
    grid, lane_paths = _ensemble_lane_tables(lanes, nominal)
    points = _physical_feature_breakpoints(grid, nominal._features)
    for (j, path) in pairs(lane_paths), c in eachindex(path.seg)
        path.L0[c] > 0 || continue
        grid.L0[c] > 0 || throw(ConnectorReferenceLengthError(j, c, grid.L0[c], path.L0[c]))
        features = lanes[j]._features
        positions = features === nothing ? _segment_feature_positions(path, c) : features[c]
        for local_s in positions
            0 < local_s < path.L0[c] || throw(ArgumentError(
                "sample $j segment $c supplied a feature outside its interior"))
            # Ratio first: a lane row as long as the nominal's then lands exactly on the
            # nominal's feature, where `local_s * L0 / L0` can round an ulp off it and
            # leave a sliver interval below the step floor.
            push!(points, grid.u0[c] + local_s * (grid.L0[c] / path.L0[c]))
        end
    end
    return sort!(unique!(points))
end

# Shared closure body for the K and Kω stacks. Route `u` to a finite row `c` on
# the nominal grid, then remap into lane j's own reference axis and scale by the
# lane's stretch: on a scalar lane build a row's `L0` IS its physical arc length,
# so `τ = L0_j[c] / L0_nom[c]` is the lane's reference-to-physical stretch and
# `u_j = u0_j[c] + τ·(u − u0_nom[c])` lands at the same authored fraction of the
# same segment. `τ · lane_gen(u_j)` is then exactly the change of variables
# `dJ_j/du = τ·K_j(q_j(u))·J_j` of docs/src/solve-workflow.md. Routing skips
# zero-length rows, so `L0_nom[c] > 0` and `τ` never divides `0/0`; the solver
# evaluates only interior points of an interval (its step's Gauss nodes), so `u` —
# hence `u_j` — stays strictly inside its row and lane-side routing agrees with the
# grid-side index.
#
# The value is lane-major: `_Lanes` of each lane's scaled static 2×2.
function _ensemble_closure(lane_gens::Vector, grid, lane_paths)
    return function (u::Real)
        c = _route_cell_index(grid, u)
        gc_u0 = grid.u0[c]
        gc_L0 = grid.L0[c]
        return _Lanes(map(eachindex(lane_gens)) do j
            lp = lane_paths[j]
            τ = lp.L0[c] / gc_L0
            uj = lp.u0[c] + τ * (u - gc_u0)
            τ * lane_gens[j](uj)
        end)
    end
end

"""
    _generator_K_lanes(lanes, nominal, λ_m) -> (u -> _Lanes of static 2×2)

The ensemble fiber generator the solver integrates: lane `j` of the returned
closure's value at `u` is `τ_cj · K_j(u_j)` — lane j's own scalar
[`generator_K`](@ref) evaluated in lane j's own built geometry at the remapped
coordinate — with the reference axis and breakpoint grid taken from `nominal`. See
docs/src/solve-workflow.md for the change of variables.
"""
function _generator_K_lanes(lanes::Vector{<:Fiber}, nominal::Fiber, λ_m::Real)
    grid, lane_paths = _ensemble_lane_tables(lanes, nominal)
    return _ensemble_closure([generator_K(f, λ_m) for f in lanes], grid, lane_paths)
end

"""
    _generator_Kω_lanes(lanes, nominal, λ_m) -> (u -> _Lanes of static 2×2)

Angular-frequency-derivative counterpart of [`_generator_K_lanes`](@ref): the same
routing, remap, and stretch, stacking each lane's [`generator_Kω`](@ref).
"""
function _generator_Kω_lanes(lanes::Vector{<:Fiber}, nominal::Fiber, λ_m::Real)
    grid, lane_paths = _ensemble_lane_tables(lanes, nominal)
    return _ensemble_closure([generator_Kω(f, λ_m) for f in lanes], grid, lane_paths)
end

"""
    _generator_K_ensemble(lanes, nominal, λ_m) -> (u -> 2×2 Complex{Particles})

[`_generator_K_lanes`](@ref) stacked entrywise: lane j's scalar 2×2 becomes particle
j of every `Complex{Particles}` entry, the generator-side mirror of the results
layer's ensemble assembly.
"""
function _generator_K_ensemble(lanes::Vector{<:Fiber}, nominal::Fiber, λ_m::Real)
    K = _generator_K_lanes(lanes, nominal, λ_m)
    return u -> _lanes_particles(K(u))
end

"""
    _generator_Kω_ensemble(lanes, nominal, λ_m) -> (u -> 2×2 Complex{Particles})

[`_generator_Kω_lanes`](@ref) stacked entrywise, as [`_generator_K_ensemble`](@ref)
stacks [`_generator_K_lanes`](@ref).
"""
function _generator_Kω_ensemble(lanes::Vector{<:Fiber}, nominal::Fiber, λ_m::Real)
    Kω = _generator_Kω_lanes(lanes, nominal, λ_m)
    return u -> _lanes_particles(Kω(u))
end

"""
    _generator_K_material_lanes(lanes, nominal, λ_m) -> (u -> _Lanes of static 2×2)

[`_generator_K_lanes`](@ref) in each lane's own material frame: lane `j` is
`τ_cj · K̃_j(u_j)` with `K̃_j` lane j's [`_generator_K_material`](@ref). The stretch
scales the frame term with the rest, `τ·ξ_j` being the rate of θ_j in `u`.
"""
function _generator_K_material_lanes(lanes::Vector{<:Fiber}, nominal::Fiber, λ_m::Real)
    grid, lane_paths = _ensemble_lane_tables(lanes, nominal)
    return _ensemble_closure([_generator_K_material(f, λ_m) for f in lanes], grid,
                             lane_paths)
end

"""
    _generator_Kω_material_lanes(lanes, nominal, λ_m) -> (u -> _Lanes of static 2×2)

Angular-frequency-derivative counterpart of [`_generator_K_material_lanes`](@ref).
"""
function _generator_Kω_material_lanes(lanes::Vector{<:Fiber}, nominal::Fiber, λ_m::Real)
    grid, lane_paths = _ensemble_lane_tables(lanes, nominal)
    return _ensemble_closure([_generator_Kω_material(f, λ_m) for f in lanes], grid,
                             lane_paths)
end

"""
    _material_frame_lanes(lanes, nominal) -> ((a, b) -> (θa, θb))

[`_material_frame`](@ref) for an ensemble: each lane's material angle at the ends of
the nominal interval `[a, b]`, remapped into the lane's own row as the generator
remaps (`_ensemble_closure`), as `_Lanes`.
"""
function _material_frame_lanes(lanes::Vector{<:Fiber}, nominal::Fiber)
    grid, lane_paths = _ensemble_lane_tables(lanes, nominal)
    lane_rows = [f._rows::_RowTable for f in lanes]
    return function (a::Real, b::Real)
        c = _route_cell_index(grid, (a + b) / 2)
        angle_at(j, u) = (lp = lane_paths[j];
                          uj = lp.u0[c] + lp.L0[c] / grid.L0[c] * (u - grid.u0[c]);
                          _with_row(_material_angle, lane_rows[j], c, lp, c,
                                    _path_local_s(lp, c, uj)))
        return (_Lanes([angle_at(j, a) for j in eachindex(lane_paths)]),
                _Lanes([angle_at(j, b) for j in eachindex(lane_paths)]))
    end
end

# Lanes whose periods in reference coordinate differ by more than this, relative, take
# no shortcut. A guard, arbitrary, dominated by the rounding of a lane's stretch and
# period: lanes strained alike (`:T_K`) agree to a few ulp.
const _LANE_PERIOD_RTOL = 1e-12

"""
    _material_periods_lanes(lanes, nominal) -> ((a, b) -> period or nothing)

[`_material_periods`](@ref) for an ensemble: the period in reference coordinate shared by
every lane on the row holding `[a, b]` — lane j's period `P_j` over its stretch `τ_cj` —
or `nothing` when any lane has none or the lanes' periods differ.
"""
function _material_periods_lanes(lanes::Vector{<:Fiber}, nominal::Fiber)
    grid, lane_paths = _ensemble_lane_tables(lanes, nominal)
    lane_rows = [f._rows::_RowTable for f in lanes]
    return function (a::Real, b::Real)
        c = _route_cell_index(grid, (a + b) / 2)
        P = nothing
        for j in eachindex(lane_paths)
            lp = lane_paths[j]
            Pj = _with_row(_material_period, lane_rows[j], c, lp, c)
            Pj === nothing && return nothing
            Pu = Pj * grid.L0[c] / lp.L0[c]
            P === nothing && (P = Pu)
            abs(Pu - P) <= _LANE_PERIOD_RTOL * P || return nothing
        end
        return P
    end
end

"""
    _fiber_rotators_lanes(lanes, nominal, breaks = fiber_breakpoints(nominal))
        -> (J0 = …, jumps = …)

[`_fiber_rotators`](@ref) for an ensemble, on the nominal grid: a rotator row sits at
its nominal entry coordinate, a breakpoint of `breaks`, and its factor there holds each
lane's own rotator matrix for that row, as `_Lanes`. Keyed on the nominal grid, never on
a lane's arc length, which differs from lane to lane under length-changing meta. `J0` is
the identity matrix when no rotator sits at the fiber entry.
"""
function _fiber_rotators_lanes(lanes::Vector{<:Fiber}, nominal::Fiber,
                               breaks = fiber_breakpoints(nominal))
    grid, _ = _ensemble_lane_tables(lanes, nominal)
    lane_rows = [f._rows::_RowTable for f in lanes]
    return _rotator_solver_inputs(
        grid, nominal._rows::_RowTable, breaks,
        c -> _Lanes([SMatrix{2,2,ComplexF64,4}(_with_row(_row_rotator, rows, c))
                     for rows in lane_rows]))
end
