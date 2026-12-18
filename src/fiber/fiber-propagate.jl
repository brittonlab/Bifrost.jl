# The fiber layer's driver of the general integrator.
#
# A fibre is integrated interval by interval in its material frame
# (src/fiber/material-frame.jl): at an interval's start J is turned into the frame, the
# general `_propagate_interval!` integrates the material-frame generator across the
# interval, and J is turned back at its end. Intervals are the fibre's breakpoints, so
# none spans a row boundary. Where the generator repeats with a period and the interval
# holds two periods or more, one period is integrated and raised to the power of the
# whole periods it holds (Floquet), and the remainder is integrated. A rotator
# (`rotator!`) is a lumped factor applied on reaching its breakpoint, in the transported
# frame J is back in by then. The same driver serves a scalar fibre (J a 2×2) and an
# ensemble (J lanes), with the frame angles, periods and rotator factors to match.

# The registry is the source of request names, stored members, prerequisites,
# and budget names. Its entries are also used when constructing availability.
const _PROPAGATION_QUANTITIES = (
    (name = :J, field = :J, prerequisites = (), budget = :J),
    (name = :J_dw, field = :J_dw, prerequisites = (:J,), budget = :J_dw),
    (name = :dgd, field = :dgd, prerequisites = (), budget = :J_dw),
    (name = :phase, field = :phase, prerequisites = (), budget = nothing),
)

"""
    PropagationProblem(input, lambda_m; quantities)

Describe a one-wavelength fiber propagation without realizing or propagating
the input. Request `:J`, `:J_dw` (with `:J`), `:dgd`, or `:phase`, each as a `Symbol`
or a string.
The scalar observables `:dgd` and `:phase` can be requested without a terminal
lab-frame connector.
"""
struct PropagationProblem{I<:Union{FiberModel,Fiber},Q<:Tuple}
    input::I
    lambda_m::Float64
    quantities::Q
    function PropagationProblem(input::I, lambda_m; quantities) where {I<:Union{FiberModel,Fiber}}
        _mcm_is_particles(lambda_m) && throw(ArgumentError("wavelength must be deterministic"))
        lambda_m isa Real && isfinite(lambda_m) && lambda_m > 0 ||
            throw(ArgumentError("wavelength must be a positive finite real in metres"))
        wavelength = Float64(lambda_m)
        isfinite(wavelength) && wavelength > 0 || throw(ArgumentError(
            "wavelength must be representable as a positive finite Float64"))
        quantities isa Tuple && !isempty(quantities) &&
            all(q -> q isa Union{Symbol,AbstractString}, quantities) ||
            throw(ArgumentError("quantities must be a nonempty tuple of symbols or strings"))
        quantities = map(Symbol, quantities)
        length(unique(quantities)) == length(quantities) ||
            throw(ArgumentError("quantity requests must be unique"))
        supported = map(entry -> entry.name, _PROPAGATION_QUANTITIES)
        all(q -> q in supported, quantities) || throw(ArgumentError("unknown propagation quantity"))
        for entry in _PROPAGATION_QUANTITIES
            entry.name in quantities || continue
            all(q -> q in quantities, entry.prerequisites) || throw(ArgumentError(
                "$(entry.name) requires $(entry.prerequisites)"))
        end
        return new{I,typeof(quantities)}(input, wavelength, quantities)
    end
end

"""
    OutputBudgets(; J = deg2rad(1), J_dw = 0.1e-15)

Requested output convergence: `J` is a Poincare rotation in radians, and
`J_dw` is measured in seconds. These estimates do not bound shared upstream
geometry, frame, spin-integration, or material errors.
"""
struct OutputBudgets
    J::Float64
    J_dw::Float64
    function OutputBudgets(; J = deg2rad(1.0), J_dw = 0.1e-15)
        (!_mcm_is_particles(J) && J isa Real && isfinite(J) && 0 < J <= π) ||
            throw(ArgumentError("J budget must be finite and in (0, π] radians"))
        (!_mcm_is_particles(J_dw) && J_dw isa Real && isfinite(J_dw) && J_dw > 0) ||
            throw(ArgumentError("J_dw budget must be finite and positive seconds"))
        angle, derivative = Float64(J), Float64(J_dw)
        isfinite(angle) && angle > 0 && isfinite(derivative) && derivative > 0 ||
            throw(ArgumentError("budgets must be representable as positive finite Float64 values"))
        return new(angle, derivative)
    end
end

"""
    SolveLimits(; max_runs = 4)

Cap the number of propagations [`solve`](@ref solve(::PropagationProblem)) runs to reach
the [`OutputBudgets`](@ref). Each run is compared with the one before it, so a solve needs
`max_runs` of 2 or more. The first run that agrees with its predecessor within the budgets
is returned, the last allowed run included; if the last allowed run does not agree, the
solve fails with a [`BudgetNotMetError`](@ref).
"""
struct SolveLimits
    max_runs::Int
    function SolveLimits(; max_runs::Integer = 4)
        max_runs > 0 || throw(ArgumentError("max_runs must be positive"))
        return new(Int(max_runs))
    end
end

# No rotators.
const _NO_JUMPS = Dict{Float64, Matrix{ComplexF64}}()
# No intermediate Jones matrices recorded.
const _NO_RECORD = (b, J) -> nothing

"""
    _propagate_fiber_frame(K, frame, breaks; J0, verbose, params,
                           period = (a, b) -> nothing, jumps = Dict(),
                           h_start = nothing, record = (b, J) -> nothing) -> (J, stats, h)

Integrate `dJ/du = K(u)·J` across the intervals of `breaks` in the frame whose angle at
an interval's ends `frame(a, b)` returns, turning `J` into the frame at each start and
out of it at each end. `K` is the generator in that frame, and `period(a, b)` its
period on the interval, or `nothing`. `jumps[b]`, where present, multiplies `J` on
reaching breakpoint `b`, as in `_propagate_piecewise`. Each interval after the first
starts from the step the previous one ended on. At each interval end, `record(b, J)` receives
the transported state after any jump there. The return values are the final `J` (a
`Matrix` for a matrix `J0`), one `PropagatorStats` per interval, and the final step.
"""
function _propagate_fiber_frame(K::TK, frame, breaks; J0, verbose::Bool,
                                params::SolverParams, period = (a, b) -> nothing,
                                jumps = _NO_JUMPS, h_start = nothing, record = _NO_RECORD) where {TK}
    # `TK` specializes the loop on a generator it only hands on, as in
    # `_propagate_interval!`, and J stays a static 2×2 whatever the frame angle: the
    # interval is then reached without dynamic dispatch, and J is not boxed.
    J = _jones_state(J0)
    stats = PropagatorStats[]
    n = length(breaks) - 1
    t_start = time()
    h = h_start
    for i in 1:n
        a, b = Float64(breaks[i]), Float64(breaks[i + 1])
        θa, θb = frame(a, b)
        Jm, st, h = _interval_floquet(K, a, b, _rotate_in(J, θa), period(a, b), params, h)
        J = _rotate_out(Jm, θb)
        haskey(jumps, b) && (J = _mul_state(jumps[b], J))
        record(b, J)
        push!(stats, st)
        verbose && _print_progress("propagate_fiber_frame", i, n, b - Float64(breaks[1]),
                                   t_start)
    end
    verbose && println(stderr)
    return _jones_result(J0, J), stats, h
end

"""
    _propagate_fiber_frame_sensitivity(K, Kω, frame, breaks; J0, verbose, params,
                                       period = (a, b) -> nothing, jumps = Dict())
        -> (J, G, stats)

[`_propagate_fiber_frame`](@ref) for the coupled Jones and sensitivity system: `G`
starts at zero and turns with `J`, the frame being independent of ω. A rotator is
achromatic, so `jumps[b]` multiplies `G` as it multiplies `J`.
"""
function _propagate_fiber_frame_sensitivity(K::TK, Kω::TKω, frame, breaks; J0,
                                            verbose::Bool, params::SolverParams,
                                            period = (a, b) -> nothing,
                                            jumps = _NO_JUMPS,
                                            h_start = nothing) where {TK,TKω}
    # Specialized and static as in `_propagate_fiber_frame`.
    J = _jones_state(J0)
    G = _jones_state(_zero_sensitivity(J0))
    stats = PropagatorStats[]
    n = length(breaks) - 1
    t_start = time()
    h = h_start
    for i in 1:n
        a, b = Float64(breaks[i]), Float64(breaks[i + 1])
        θa, θb = frame(a, b)
        Jm, Gm, st, h = _interval_floquet_sensitivity(K, Kω, a, b, _rotate_in(J, θa),
                                                      _rotate_in(G, θa), period(a, b),
                                                      params, h)
        J = _rotate_out(Jm, θb)
        G = _rotate_out(Gm, θb)
        if haskey(jumps, b)
            J, G = _mul_state(jumps[b], J), _mul_state(jumps[b], G)
        end
        push!(stats, st)
        verbose && _print_progress("propagate_fiber_frame_sensitivity", i, n, b - Float64(breaks[1]),
                                   t_start)
    end
    verbose && println(stderr)
    return _jones_result(J0, J), _jones_result(J0, G), stats, h
end

# The number of whole periods `P` on `[a, b]` worth a shortcut: none below two, where
# one period's integration plus the remainder is no shorter than the interval.
_floquet_periods(a, b, ::Nothing) = 0
function _floquet_periods(a, b, P::Real)
    n = floor(Int, (b - a) / P)
    return n >= 2 ? n : 0
end

# Propagate J across [a, b]: directly, or as `n` whole periods of the one-period
# propagator M, then the remainder. The first step is `h_start`, and the step the
# integration ended on is returned with J and the step counts.
function _interval_floquet(K::TK, a, b, J, P, params, h_start) where {TK}
    n = _floquet_periods(a, b, P)
    n == 0 && return _propagate_interval!(K, a, b, J; params, h_start)
    _check_period(K, a, P)
    M, st1, h = _propagate_interval!(K, a, a + P, _identity_like(J); params, h_start)
    Mn, _ = _block_power(_jones_state(M), _zero_sensitivity_state(M), n)
    J, st2, h = _propagate_interval!(K, a + n * P, b, _mul_state(Mn, _jones_state(J));
                                     params, h_start = h)
    return J, _add_stats(st1, st2), h
end

# The same for the coupled system: the one-period block propagator [M F; 0 M] raised to
# the n-th power acts on [G; J] as (J, G) ↦ (Mⁿ·J, Mⁿ·G + Fₙ·J).
function _interval_floquet_sensitivity(K::TK, Kω::TKω, a, b, J, G, P, params,
                                       h_start) where {TK,TKω}
    n = _floquet_periods(a, b, P)
    n == 0 && return _propagate_interval_sensitivity!(K, Kω, a, b, J; G0 = G, params,
                                                      h_start)
    _check_period(K, a, P)
    _check_period(Kω, a, P)
    I2 = _identity_like(J)
    M, F, st1, h = _propagate_interval_sensitivity!(K, Kω, a, a + P, I2;
                                                    G0 = _zero_sensitivity_state(I2),
                                                    params, h_start)
    Mn, Fn = _block_power(_jones_state(M), _jones_state(F), n)
    J, G = _jones_state(J), _jones_state(G)
    Jn, Gn = _mul_state(Mn, J), _add_state(_mul_state(Mn, G), _mul_state(Fn, J))
    J, G, st2, h = _propagate_interval_sensitivity!(K, Kω, a + n * P, b, Jn; G0 = Gn,
                                                    params, h_start = h)
    return J, G, _add_stats(st1, st2), h
end

_add_stats(s1::PropagatorStats, s2::PropagatorStats) =
    PropagatorStats(s1.accepted_steps + s2.accepted_steps,
                    s1.rejected_steps + s2.rejected_steps)

# [M F; 0 M]ⁿ = [Mⁿ Fₙ; 0 Mⁿ] by repeated squaring: (A, B)·(C, D) = (A·C, A·D + B·C).
function _block_power(M, F, n::Int)
    RA, RB = _identity_like(M), _zero_sensitivity_state(M)
    A, B = M, F
    while n > 0
        if isodd(n)
            RA, RB = _mul_state(A, RA), _add_state(_mul_state(A, RB), _mul_state(B, RA))
        end
        A, B = _mul_state(A, A), _add_state(_mul_state(A, B), _mul_state(B, A))
        n >>= 1
    end
    return RA, RB
end

# The state algebra the shortcut needs, on a static 2×2 or on lanes of them.
_identity_like(::AbstractMatrix) = SMatrix{2,2,ComplexF64,4}(1, 0, 0, 1)
_identity_like(J::_Lanes) = _identity_lanes(length(J))
_zero_sensitivity_state(J::AbstractMatrix) = zero(SMatrix{2,2,ComplexF64,4})
_zero_sensitivity_state(J::_Lanes) = _zero_sensitivity(J)
_mul_state(A::AbstractMatrix, B::AbstractMatrix) = _mul22(A, B)
_mul_state(A::_Lanes, B::_Lanes) = _Lanes(map(_mul22, A.v, B.v))
_add_state(A::AbstractMatrix, B::AbstractMatrix) = A + B
_add_state(A::_Lanes, B::_Lanes) = _Lanes(A.v .+ B.v)

# Throw unless K repeats after P from `a`: at two points of the first period and one
# period later, the generators agree to 1e-9 of their size. A guard, arbitrary: a wrong
# period moves the bend axis by O(1); rounding of the frame angle moves K̃ by ~1e-12.
function _check_period(K, a, P)
    for x in (0.29, 0.71)
        u = a + x * P
        mismatch = _relative_mismatch(K(u), K(u + P))
        mismatch <= 1e-9 || throw(MaterialPeriodError(a, P, mismatch))
    end
    return nothing
end

_relative_mismatch(A::AbstractMatrix, B::AbstractMatrix) =
    maximum(abs, A - B) / max(maximum(abs, A), floatmin(Float64))
_relative_mismatch(A::_Lanes, B::_Lanes) = maximum(map(_relative_mismatch, A.v, B.v))

"""
    _fiber_jones_positions(fiber, λ_m, positions; params) -> (; arriving, leaving)

The Jones matrices from the entry of the single realization `fiber` to each of the
sorted `positions` (arc length in m, within `[s_start, s_end]`), in the transported frame
at that position. The integration is the endpoint solve's own: interval by interval in the
material frame, with the Floquet shortcut, and the positions join the fiber's breakpoints
as interval ends. `leaving` holds the state leaving each position and `arriving` the state
reaching it; they differ only where a rotator sits, `leaving` having passed it. At
`s_end`, `leaving` turned into the lab basis by the endpoint frames is the `J` of
[`solve`](@ref solve(::PropagationProblem)) at the same controls.
"""
function _fiber_jones_positions(f::Fiber, λ_m::Real, positions::AbstractVector{<:Real};
                                params::SolverParams)
    getfield(f, :_samples) === nothing || throw(ArgumentError(
        "Jones matrices at positions need one fiber realization; select a sample with " *
        "scalarize(fiber, i)"))
    _assert_deterministic_wavelength(λ_m)
    issorted(positions) || throw(ArgumentError("positions must be sorted"))
    M = SMatrix{2,2,ComplexF64,4}
    isempty(positions) && return (arriving = M[], leaving = M[])
    first(positions) >= f.s_start && last(positions) <= f.s_end || throw(ArgumentError(
        "positions must lie on the fiber, in [$(f.s_start), $(f.s_end)] m"))
    inputs = _run_inputs(f, Float64(λ_m), false)
    breaks = sort!(unique!(vcat(inputs.breaks, Float64.(positions))))
    leaving = Dict{Float64,M}(breaks[1] => M(inputs.J0))
    arriving = Dict{Float64,M}(breaks[1] => one(M))
    function record(b, J)
        leaving[b] = M(J)
        arriving[b] = haskey(inputs.jumps, b) ? inputs.jumps[b]' * J : J
    end
    _propagate_fiber_frame(inputs.K, inputs.frame, breaks; J0 = inputs.J0, verbose = false,
                           params, period = inputs.period, jumps = inputs.jumps, record)
    return (arriving = [arriving[Float64(p)] for p in positions],
            leaving = [leaving[Float64(p)] for p in positions])
end
