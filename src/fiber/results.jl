"""
    ParticleSolveError(particle_index, cause)

Realizing one lane of an uncertain model failed, for example because no connector of
radius `min_bend_radius` reaches its target in that lane
([`ConnectorInfeasibleError`](@ref)), or because the expansion joint of a connector in a
fiber carrying `:T_K` or `:tension` meta cannot give it its length
([`ConnectorJointError`](@ref)). `particle_index` is the
aligned particle index and `cause` the underlying scalar exception: a
[`BuildSiteError`](@ref) naming the segment when building one segment failed. Lane
feasibility is not checked in advance: lanes build concurrently, and the lowest-index
infeasible lane is reported.
"""
struct ParticleSolveError <: Exception
    particle_index::Int
    cause::Exception
end

function Base.showerror(io::IO, e::ParticleSolveError)
    print(io, "ParticleSolveError: ensemble particle ", e.particle_index,
          " failed: ")
    showerror(io, e.cause)
end

# Run one lane's realization, tagging any failure with the particle index.
function _particle_stage(f::Function, i::Int)
    try
        return f()
    catch err
        err isa ParticleSolveError && rethrow()
        throw(ParticleSolveError(i, err))
    end
end

# `f(x)` for every `x` in `xs`, each as its own task, collected in the order of `xs`.
# Callers must make concurrent calls safe when `f` captures mutable state.
# Every task finishes before a failure surfaces; the first failure in `xs` order
# is rethrown as its own exception, not a `TaskFailedException`.
function _map_tasks(f, xs)
    tasks = [Threads.@spawn f(x) for x in xs]
    waitall(tasks; failfast = false, throw = false)
    for t in tasks
        istaskfailed(t) && throw(t.exception)
    end
    return [fetch(t) for t in tasks]
end

"""
    solve(model::FiberModel; uncertainty = nothing) -> Fiber

Realize a `PathModel`-based fiber. Supply a `ParticleGroupSolution` for
particle-valued inputs; its samples remain aligned and can be inspected with
`scalarize(fiber, i)`. The fiber holds its own copy of `uncertainty`. Scalar fibers need
no group.
"""
function solve(model::FiberModel; uncertainty::Union{Nothing,ParticleGroupSolution} = nothing)
    model._physical_path || throw(ArgumentError("solve(FiberModel) requires a PathModel"))
    if uncertainty === nothing
        # `_group_project_model` throws on a model that holds Particles.
        return _fiber_scalar_model(_group_project_model(model, nothing, 0))
    end
    # Every realization takes the nominal fiber's lab point and the model's sites, each
    # read once.
    lab_point = _labframe_point(model)
    sites = _model_particle_sites(model)
    # The fiber, and every solution sharing it, holds its own copy of the draw record: a
    # registration's distribution can be mutable, and the caller keeps `uncertainty`.
    uncertainty = deepcopy(uncertainty)
    samples = _map_tasks(1:uncertainty.nsamples) do i
        _particle_stage(i) do
            fiber = Fiber(_group_project_model(model, uncertainty, i; lab_point, sites))
            _fiber_with_provenance(fiber, uncertainty, i)
        end
    end
    nominal = Fiber(_group_project_model(model, uncertainty, 0; lab_point, sites))
    return _sampled_fiber(nominal, samples, uncertainty)
end

# The solve of one deterministic case: the coupled sensitivity solve and DGD, or,
# with `sensitivity = false`, the Jones solve alone (`J_dw` and `dgd` are `nothing`).
# The single place this layer touches the solver. `K` and `Kω` build the material-frame
# generators, `frame` gives the frame's angles and `period` the generator's period
# (src/fiber/fiber-propagate.jl); `J0` and `jumps` are the rotators at the fiber entry
# and at later breakpoints, as 2×2s for a scalar fiber or lanes for an ensemble, whose
# results come back as `Particles`.
function _solve_case(K, Kω, frame, period, breaks; sensitivity::Bool, verbose::Bool,
                     params::SolverParams, J0 = Matrix{ComplexF64}(I, 2, 2),
                     jumps = Dict{Float64, Matrix{ComplexF64}}())
    if sensitivity
        J, J_dw, stats = _propagate_fiber_frame_sensitivity(K(), Kω(), frame, breaks; J0,
                                                            verbose, params, period, jumps)
        return (; J = _ensemble_value(J), J_dw = _ensemble_value(J_dw),
                dgd = _ensemble_dgd(J, J_dw), stats)
    end
    J, stats = _propagate_fiber_frame(K(), frame, breaks; J0, verbose, params, period,
                                      jumps)
    return (; J = _ensemble_value(J), J_dw = nothing, dgd = nothing, stats)
end

_ensemble_value(J::AbstractMatrix) = J
_ensemble_value(J::_Lanes) = _lanes_particles(J)

# DGD lane by lane in Float64, gathered into `Particles` once: on `Particles` entries it
# would compile anew for every particle count.
_ensemble_dgd(J::AbstractMatrix, G::AbstractMatrix) = _dgd_unchecked(J, G)
_ensemble_dgd(J::_Lanes, G::_Lanes) = Particles(map(_dgd_unchecked, J.v, G.v))

# The identity Jones matrix on every one of `n` lanes.
_identity_lanes(n::Int) = _Lanes(fill(SMatrix{2,2,ComplexF64,4}(1, 0, 0, 1), n))

# An ensemble's entry factor: the lanes' rotators where one sits at the fiber entry, else
# the identity matrix `_fiber_rotators_lanes` returns, as identity lanes.
_lanes_entry(J0::_Lanes, n::Int) = J0
function _lanes_entry(J0::AbstractMatrix, n::Int)
    J0 == I || throw(ArgumentError("an ensemble's entry factor is lanes or the identity"))
    return _identity_lanes(n)
end

"""
    _fiber_state_trace(f, λ_m, s_samples; input_state = Canonical.V(),
                       params = SolverParams()) -> Vector{<:StokesVector}

Output polarization state `S(s) = stokes(J(s) * input_state)` at each `s` in
sorted `s_samples ⊆ [f.s_start, f.s_end]`, where `J(s)` is the end-to-end
Jones matrix from `f.s_start` to `s`.

Drives the same local generator (`generator_K`) and primitive step
(`_propagate_interval!`), merging `s_samples` into the
fiber's own breakpoint grid (`fiber_breakpoints`) so the adaptive step
controller only ever integrates the smooth sub-intervals delimited by
breakpoints — the same invariant `_propagate_piecewise` itself respects, just
with the intermediate `J` recorded at the extra points instead of discarded.
Rotators apply where they sit, so a sample at a rotator's coordinate records the state
it leaves.
Backs the Poincaré-sphere trajectory in `inspect(fiber; ...)`; it is not part
of the public propagation solution.
"""
function _fiber_state_trace(
    f::Fiber,
    λ_m::Real,
    s_samples::AbstractVector{<:Real};
    input_state::JonesVector = Canonical.V(),
    params::SolverParams = SolverParams(),
)
    _require_labframe(f)
    _assert_deterministic_wavelength(λ_m)
    @assert issorted(s_samples)
    isempty(s_samples) && return StokesVector{Float64}[]
    @assert first(s_samples) >= f.s_start - 1e-9 && last(s_samples) <= f.s_end + 1e-9

    breaks = sort(unique(vcat(fiber_breakpoints(f), collect(Float64, s_samples))))
    K = generator_K(f, λ_m)
    rotators = _fiber_rotators(f, breaks)
    turn(J, s) = haskey(rotators.jumps, s) ? Matrix(rotators.jumps[s]) * J : J
    J = Matrix{ComplexF64}(rotators.J0)
    state_at(J) = stokes(JonesMatrix(J) * input_state)
    out = Vector{StokesVector{Float64}}(undef, length(s_samples))
    si = 1
    while si <= length(s_samples) && s_samples[si] <= breaks[1]
        out[si] = state_at(J)
        si += 1
    end
    h = nothing
    for i in 1:(length(breaks) - 1)
        sL, sR = breaks[i], breaks[i + 1]
        J, _, h = _propagate_interval!(K, sL, sR, J; params = params, h_start = h)
        J = turn(J, sR)
        while si <= length(s_samples) && s_samples[si] <= sR
            out[si] = state_at(J)
            si += 1
        end
    end
    return out
end
