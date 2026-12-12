# Output-budget propagation. The existing fixed-control kernel remains the sole
# integrator; this layer measures convergence of its results in the lab basis.

"""
    LabPortError

A realized fiber endpoint does not meet the required lab position or tangent.
The error records the endpoint, physical coordinates, and sample index if any.
"""
struct LabPortError <: Exception
    endpoint::Symbol
    sample_index::Union{Nothing,Int}
    position::Vector{Float64}
    tangent::Vector{Float64}
    reason::Symbol
end

function Base.showerror(io::IO, e::LabPortError)
    print(io, "invalid ", e.endpoint, " lab port at sample ", e.sample_index,
          ": ", e.reason, ", position=", e.position, ", tangent=", e.tangent)
end

function _endpoint_record(fiber::Fiber, s::Real)
    frame = bishop_frame(fiber.path, s)
    return (; position = frame.position, tangent = frame.tangent,
            bishop_e1 = frame.bishop_e1, bishop_e2 = frame.bishop_e2)
end

function _validated_endpoints(fiber::Fiber; sample_index = fiber.sample_index,
                              require_labframe::Bool = true)
    getfield(fiber, :path) === nothing && throw(LabPortError(
        :start, sample_index, Float64[], Float64[], :missing_path))
    start = _endpoint_record(fiber, fiber.s_start)
    finish = _endpoint_record(fiber, fiber.s_end)
    if !isapprox(start.position, collect(START_DEFAULT); atol = 1e-8, rtol = 0) ||
       !isapprox(start.tangent, collect(START_TANGENT_DEFAULT); atol = 1e-9, rtol = 0)
        throw(LabPortError(:start, sample_index, start.position, start.tangent,
                           :position_or_tangent))
    end
    if !all(isfinite, finish.position) ||
       !isapprox(finish.tangent, collect(LAB_TANGENT_DEFAULT); atol = 1e-9, rtol = 0)
        throw(LabPortError(:end, sample_index, finish.position, finish.tangent,
                           :position_or_tangent))
    end
    if require_labframe && (!fiber._physical_path || !fiber._has_labframe)
        throw(LabPortError(:end, sample_index, finish.position, finish.tangent,
                           :missing_labframe))
    end
    return start, finish
end

# Each column maps one transported transverse axis into lab (H=+y, V=+z).
_endpoint_lab_basis(endpoint) = @SMatrix [endpoint.bishop_e1[2] endpoint.bishop_e2[2];
                                          endpoint.bishop_e1[3] endpoint.bishop_e2[3]]

_sample_component(x, i::Int) = _mcm_is_particles(x) ? x.particles[i] : x
_sample_complex(x::Complex, i::Int) = complex(_sample_component(real(x), i),
                                               _sample_component(imag(x), i))
_sample_complex(x::Real, i::Int) = _sample_component(x, i)
_sample_matrix(A::AbstractMatrix, i::Int) = @SMatrix [
    _sample_complex(A[1, 1], i) _sample_complex(A[1, 2], i);
    _sample_complex(A[2, 1], i) _sample_complex(A[2, 2], i)
]

_lab_matrix(J::AbstractMatrix, start::NamedTuple, finish::NamedTuple) =
    _endpoint_lab_basis(finish) * J * transpose(_endpoint_lab_basis(start))

function _lab_matrix(J::AbstractMatrix, starts::AbstractVector, finishes::AbstractVector)
    length(starts) == length(finishes) || throw(ArgumentError("endpoint count mismatch"))
    matrices = [_lab_matrix(_sample_matrix(J, i), starts[i], finishes[i])
                for i in eachindex(starts)]
    return _lanes_particles(_Lanes(matrices))
end

# The difference is raw, without phase alignment. For lossless SU(2) matrices,
# this is the inverse of 2sqrt(2)sin(theta/4); differences beyond its domain
# fail rather than being disguised by a clamp.
function _jones_angle_difference(A::AbstractMatrix, B::AbstractMatrix)
    raw = sqrt(sum(abs2, A - B))
    ratio = raw / (2sqrt(2.0))
    return ratio <= 1 ? 4asin(ratio) : Inf
end

function _output_differences(coarse, fine, nsamples::Int; sensitivity::Bool)
    jones = Float64[]
    derivative = sensitivity ? Float64[] : nothing
    dgd = sensitivity ? Float64[] : nothing
    for i in 1:nsamples
        J0, J1 = _sample_matrix(coarse.J, i), _sample_matrix(fine.J, i)
        push!(jones, _jones_angle_difference(J0, J1))
        if sensitivity
            G0, G1 = _sample_matrix(coarse.J_dw, i), _sample_matrix(fine.J_dw, i)
            push!(derivative, sqrt(sum(abs2, G1 - G0)))
            push!(dgd, abs(_dgd_unchecked(J1, G1) - _dgd_unchecked(J0, G0)))
        end
    end
    return (; J = jones, J_dw = derivative, dgd)
end

# Each sample is measured independently. The largest normalized error governs
# acceptance, so a favorable nominal or first sample cannot hide another lane.
function _worst_output_difference(differences, budgets::OutputBudgets)
    worst = (quantity = :J, budget = budgets.J, estimate = differences.J[1], index = 1)
    ratio = worst.estimate / worst.budget
    for (quantity, values, budget) in ((:J, differences.J, budgets.J),
                                       (:J_dw, differences.J_dw, budgets.J_dw),
                                       (:J_dw, differences.dgd, budgets.J_dw))
        values === nothing && continue
        for (i, value) in pairs(values)
            if !isfinite(value) || value / budget > ratio
                worst = (; quantity, budget, estimate = value, index = i)
                ratio = value / budget
            end
        end
    end
    return worst
end

# The input a solution holds. Nothing reachable from a `Fiber` can be written to
# (test/test_fiber_immutable.jl), except its draw record, which is its own copy; so a
# solution shares the fiber. A draw record can hold mutable distributions, so a solution
# holds its own copy of one the caller supplies. A `FiberModel` holds the authored path,
# which its caller can still change, so a solution holds a copy of both.
_snapshot_propagation_input(problem::PropagationProblem{<:Fiber}, uncertainty) =
    (problem, deepcopy(uncertainty))

function _snapshot_propagation_input(problem::PropagationProblem{<:FiberModel},
                                     uncertainty)
    memo = IdDict{Any,Any}()
    uncertainty === nothing || (memo[uncertainty.identity] = uncertainty.identity)
    snapshot, copied_uncertainty = Base.deepcopy_internal((problem, uncertainty), memo)
    return snapshot, copied_uncertainty
end

"""
    PropagationRun

The effective kernel controls, per-interval work counts, and output differences
for one run. The first run has no comparison and its estimate is `nothing`.
"""
struct PropagationRun{E}
    params::SolverParams
    intervals::Vector{PropagatorStats}
    error_estimates::E
end

"""
    PropagationSolution

One wavelength's requested optical data, realized fiber, endpoint frames when
needed for Jones matrices,
uncertainty provenance, budgets, effective controls, convergence estimates,
and ordered propagation-run records. Unrequested quantities are
[`NotComputedError`](@ref). Estimates do not bound shared upstream numerical errors.

`J` is a [`JonesMatrix`](@ref Bifrost.PolarizationMath.JonesMatrix) in the lab basis.
`J_dw`, its derivative with respect to angular frequency in seconds, is a plain matrix:
it is not a Jones operator. Select one sample of an uncertain solution with
[`scalarize`](@ref scalarize(::PropagationSolution, ::Integer))`(solution, i)`.
"""
struct PropagationSolution{P,F,A,Z,TJ,TG,TD,TP,B,L,E,R}
    problem::P
    fiber::F
    start::A
    var"end"::Z
    lambda_m::Float64
    J::TJ
    J_dw::TG
    dgd::TD
    phase::TP
    available::Tuple{Vararg{Symbol}}
    budgets::B
    limits::L
    error_estimates::E
    params::Union{Nothing,SolverParams}
    stats::R
    uncertainty::Union{Nothing,ParticleGroupSolution}
end

"""
    scalarize(solution::PropagationSolution, i::Integer) -> PropagationSolution

Select sample `i` of a solution whose fiber retains uncertainty samples. The return
value holds only what belongs to sample `i`: its computed quantities, endpoint frames,
and error estimates, and its fiber,
[`scalarize`](@ref scalarize(::Fiber, ::Integer))`(solution.fiber, i)`, which keeps its
group and sample index. Unrequested quantities stay [`NotComputedError`](@ref). The
wavelength and the list of available quantities are kept. The fields that describe the
ensemble solve, `problem`, `budgets`, `limits`, `params`, and `stats`, are `nothing`;
read them from `solution`.

An index outside `1:particle_count(solution.fiber)` throws `ArgumentError`. A scalar
solution is returned unchanged for any `i`.
"""
function scalarize(solution::PropagationSolution, i::Integer)
    particle_count(solution.fiber) === nothing && return solution
    fiber = scalarize(solution.fiber, i)
    i = Int(i)
    start = solution.start === nothing ? nothing : solution.start[i]
    finish = getproperty(solution, :end)
    finish = finish === nothing ? nothing : finish[i]
    J = solution.J isa NotComputedError ? solution.J :
        JonesMatrix(_sample_matrix(solution.J, i))
    J_dw = solution.J_dw isa NotComputedError ? solution.J_dw :
        _sample_complex.(solution.J_dw, i)
    dgd = solution.dgd isa NotComputedError ? solution.dgd :
        _sample_component(solution.dgd, i)
    phase = solution.phase isa NotComputedError ? solution.phase :
        _sample_component(solution.phase, i)
    return PropagationSolution(nothing, fiber, start, finish, solution.lambda_m,
        J, J_dw, dgd, phase, solution.available, nothing, nothing,
        _sample_estimates(solution.error_estimates, i), nothing, nothing,
        solution.uncertainty)
end

# Estimates hold one entry per sample; a scalar solve's hold one.
_sample_estimates(::Nothing, i::Int) = nothing
_sample_estimates(estimates::NamedTuple, i::Int) =
    map(values -> values === nothing ? nothing : values[i:i], estimates)

"""
    FiberStepUnderflowError(index, segment, s_local, segment_length, s, path_length, cause)

A [`StepUnderflowError`](@ref) located on a fiber: the step size fell below its floor
`s_local` m into segment `index` (`segment`, of arc length `segment_length` m), at arc
length `s` of the path's `path_length` m. On a fiber that retains uncertainty samples,
the samples share one step sequence on the nominal path, so `segment` is the nominal
path's segment and no single sample is named. The message names the segment; the
coordinates are in the fields.
"""
struct FiberStepUnderflowError <: Exception
    index::Int
    segment::AbstractPathSegment
    s_local::Float64
    segment_length::Float64
    s::Float64
    path_length::Float64
    cause::StepUnderflowError
end

Base.showerror(io::IO, e::FiberStepUnderflowError) =
    print(io, "step size underflow in ", segment_label(e.segment, e.index))

# Locate a solver step underflow on `fiber`, whose step sequence runs on its own path, or
# on the nominal path when it retains samples.
function _fiber_step_underflow(fiber::Fiber, err::StepUnderflowError)
    lanes = getfield(fiber, :_samples)
    path = lanes === nothing ? fiber.path : getfield(fiber, :_nominal).path
    c = _route_cell_index(path, err.s)
    return FiberStepUnderflowError(c, path.seg[c].segment, err.s - path.u0[c],
                                   path.L0[c], err.s, path.u0[end] + path.L0[end], err)
end

# What every run of one solve reads unchanged, since the fiber and wavelength are fixed:
# the material-frame generators (`Kω` only with `sensitivity`), the frame and its
# periods, the breakpoint grid, and the rotator factors on that grid.
function _run_inputs(fiber::Fiber, lambda_m::Float64, sensitivity::Bool)
    lanes = getfield(fiber, :_samples)
    if lanes === nothing
        breaks = fiber_breakpoints(fiber)
        rotators = _fiber_rotators(fiber, breaks)
        return (; K = _generator_K_material(fiber, lambda_m),
                Kω = sensitivity ? _generator_Kω_material(fiber, lambda_m) : nothing,
                frame = _material_frame(fiber), period = _material_periods(fiber),
                breaks, J0 = Matrix(rotators.J0), jumps = rotators.jumps)
    end
    _validate_retained_fiber(fiber)
    nominal = getfield(fiber, :_nominal)
    breaks = _ensemble_feature_breakpoints(lanes, nominal)
    rotators = _fiber_rotators_lanes(lanes, nominal, breaks)
    return (; K = _generator_K_material_lanes(lanes, nominal, lambda_m),
            Kω = sensitivity ? _generator_Kω_material_lanes(lanes, nominal, lambda_m) :
                 nothing,
            frame = _material_frame_lanes(lanes, nominal),
            period = _material_periods_lanes(lanes, nominal), breaks,
            J0 = _lanes_entry(rotators.J0, length(lanes)), jumps = rotators.jumps)
end

# One run at the controls `params`, from the inputs `_run_inputs` built.
_fixed_budget_run(inputs::NamedTuple, sensitivity::Bool, params::SolverParams) =
    _solve_case(() -> inputs.K, () -> inputs.Kω, inputs.frame, inputs.period,
                inputs.breaks; sensitivity, verbose = false, params, J0 = inputs.J0,
                jumps = inputs.jumps)

_fixed_budget_run(fiber::Fiber, lambda_m::Float64, sensitivity::Bool,
                  params::SolverParams) =
    _fixed_budget_run(_run_inputs(fiber, lambda_m, sensitivity), sensitivity, params)

function _lab_run(run, starts, finishes; sensitivity::Bool)
    J = _lab_matrix(run.J, starts, finishes)
    G = sensitivity ? _lab_matrix(run.J_dw, starts, finishes) : nothing
    return (; J, J_dw = G, stats = run.stats)
end

# The relative tolerance each budget asks of the first run; `J_dw` asks only when the
# derivative is integrated.
function _budget_rtols(budgets::OutputBudgets, sensitivity::Bool)
    limit_J = 2sqrt(2.0) * sin(budgets.J / 4)
    rtol_J = min(1e-5, limit_J / 1000)
    # 1e-5 per picosecond of `J_dw` budget. The scale is empirical. A step's `J_dw`
    # tolerance grows with rtol·‖J_dw‖, and the Floquet shortcut multiplies one period's
    # `J_dw` error by the period count, so a first run that follows the `J` budget alone
    # leaves a long spun fiber outside its `J_dw` budget at the run limit
    # (test/test_output_budgets.jl).
    rtol_J_dw = sensitivity ? budgets.J_dw / 1e-12 * 1e-5 : Inf
    return rtol_J, rtol_J_dw
end

function _initial_budget_params(budgets::OutputBudgets, sensitivity::Bool;
                                warm_start::Bool = true)
    rtol = min(_budget_rtols(budgets, sensitivity)...)
    # A step may spend a thousandth of the `J_dw` budget, as `rtol` does of the `J`
    # budget. The share is arbitrary: agreement between successive runs, not this share,
    # establishes the budget.
    return SolverParams(; rtol, atol = rtol / 1000, atol_J_dw = budgets.J_dw / 1000,
                        warm_start)
end

# The budget whose tolerance the first run took, named by a stop that comes before any run
# has an estimate to blame.
function _binding_budget(budgets::OutputBudgets, sensitivity::Bool)
    rtol_J, rtol_J_dw = _budget_rtols(budgets, sensitivity)
    return rtol_J_dw < rtol_J ? (:J_dw, budgets.J_dw) : (:J, budgets.J)
end

_tighter_budget_params(p::SolverParams) = SolverParams(rtol = p.rtol / 32, atol = p.atol / 32,
    atol_J_dw = p.atol_J_dw / 32, h_init = p.h_init, h_max = p.h_max, h_min = p.h_min,
    safety = p.safety, growth_max = p.growth_max, shrink_min = p.shrink_min,
    warm_start = p.warm_start)

"""
    solve(problem::PropagationProblem; uncertainty = nothing,
          budgets = OutputBudgets(), limits = SolveLimits(), require_labframe = true,
          warm_start = true)

Realize or reuse the fiber and refine propagation until the requested output
differences pass. The solution shares a `Fiber` input, which cannot change after
construction, and holds its own copy of a `FiberModel` input, so changing the model's
path afterward leaves the solution unchanged. Jones matrix requests validate the lab
ports. DGD and phase are scalar observables available without a terminal lab frame. The
returned estimates do not bound shared upstream numerical errors.

With `require_labframe = false`, a Jones matrix request accepts a fiber that ends without
a `labframe!` connector, such as one whose end moves when its segments are heated. The
fiber must still start at the lab origin along `+x` and end along `+x`, and the returned
matrices map the lab basis (H along `+y`, V along `+z`) at the start to that basis at
the end, wherever the end lies.

`warm_start` sets [`SolverParams`](@ref)`.warm_start` on every run: `false` starts each
breakpoint interval with a hundredth of its length.
"""
function solve(problem::PropagationProblem;
               uncertainty::Union{Nothing,ParticleGroupSolution} = nothing,
               budgets::OutputBudgets = OutputBudgets(), limits::SolveLimits = SolveLimits(),
               require_labframe::Bool = true, warm_start::Bool = true)
    snapshot, supplied = _snapshot_propagation_input(problem, uncertainty)
    if snapshot.input isa Fiber
        fiber = snapshot.input
        group = _fiber_uncertainty(fiber, supplied)
    else
        fiber = solve(snapshot.input; uncertainty = supplied)
        group = fiber.uncertainty
    end
    _validate_retained_fiber(fiber)
    lanes = getfield(fiber, :_samples)
    sampled = lanes !== nothing
    nsamples = sampled ? length(lanes) : 1
    needs_lab = :J in snapshot.quantities
    if needs_lab
        if sampled
            records = [_validated_endpoints(lanes[i]; sample_index = i, require_labframe)
                       for i in eachindex(lanes)]
            starts, finishes = first.(records), last.(records)
        else
            starts, finishes = _validated_endpoints(fiber; require_labframe)
        end
    else
        starts, finishes = nothing, nothing
    end
    requested_phase = :phase in snapshot.quantities
    phase = requested_phase ? common_mode_phase(fiber; λ_m = snapshot.lambda_m) :
        NotComputedError(:phase, snapshot.quantities)
    needs_propagation = needs_lab || :dgd in snapshot.quantities
    if !needs_propagation
        unavailable(field) = NotComputedError(field, snapshot.quantities)
        return PropagationSolution(snapshot, fiber, starts, finishes,
            snapshot.lambda_m, unavailable(:J), unavailable(:J_dw), unavailable(:dgd),
            phase, snapshot.quantities, budgets, limits, nothing, SolverParams(; warm_start),
            PropagationRun[], group)
    end
    sensitivity = :J_dw in snapshot.quantities || :dgd in snapshot.quantities
    params = _initial_budget_params(budgets, sensitivity; warm_start)
    inputs = _run_inputs(fiber, snapshot.lambda_m, sensitivity)
    runs = PropagationRun[]
    previous = nothing
    previous_estimates = nothing
    for run_index in 1:limits.max_runs
        if !(isfinite(params.rtol) && isfinite(params.atol) && params.rtol > 0 && params.atol > 0)
            binding, binding_budget = _binding_budget(budgets, sensitivity)
            throw(BudgetNotMetError(binding, binding_budget, nothing, :stagnation, :fiber,
                                    fiber.sample_index, run_index - 1, limits.max_runs))
        end
        fixed = try
            _fixed_budget_run(inputs, sensitivity, params)
        catch err
            if err isa StepUnderflowError
                worst = previous_estimates
                binding, binding_budget = _binding_budget(budgets, sensitivity)
                quantity = worst === nothing ? binding : worst.quantity
                budget = worst === nothing ? binding_budget : worst.budget
                estimate = worst === nothing ? nothing : worst.estimate
                context = worst === nothing || !sampled ? fiber.sample_index : worst.index
                throw(BudgetNotMetError(quantity, budget, estimate, :stagnation,
                                        :fiber, context, run_index, limits.max_runs,
                                        _fiber_step_underflow(fiber, err)))
            end
            rethrow()
        end
        current = needs_lab ? _lab_run(fixed, starts, finishes; sensitivity) : fixed
        differences = previous === nothing ? nothing :
            _output_differences(previous, current, nsamples; sensitivity)
        push!(runs, PropagationRun(params, fixed.stats, differences))
        if differences !== nothing
            worst = _worst_output_difference(differences, budgets)
            context = sampled ? worst.index : fiber.sample_index
            if isfinite(worst.estimate) && worst.estimate <= worst.budget
                matrix = needs_lab ? JonesMatrix(current.J) :
                    NotComputedError(:J, snapshot.quantities)
                derivative = :J_dw in snapshot.quantities ? current.J_dw :
                    NotComputedError(:J_dw, snapshot.quantities)
                delay = :dgd in snapshot.quantities ? fixed.dgd :
                    NotComputedError(:dgd, snapshot.quantities)
                return PropagationSolution(snapshot, fiber, starts, finishes,
                    snapshot.lambda_m, matrix, derivative, delay, phase, snapshot.quantities,
                    budgets, limits, differences, params, runs, group)
            end
            if run_index == limits.max_runs
                throw(BudgetNotMetError(worst.quantity, worst.budget, worst.estimate,
                                        :run_limit, :fiber, context, run_index, limits.max_runs))
            end
            if previous_estimates !== nothing && worst.estimate > 0 &&
               worst.estimate == previous_estimates.estimate &&
               worst.quantity == previous_estimates.quantity && worst.index == previous_estimates.index
                throw(BudgetNotMetError(worst.quantity, worst.budget, worst.estimate,
                                        :stagnation, :fiber, context, run_index, limits.max_runs))
            end
            previous_estimates = worst
        elseif run_index == limits.max_runs
            throw(BudgetNotMetError(:J, budgets.J, nothing, :run_limit, :fiber,
                                    fiber.sample_index, run_index, limits.max_runs))
        end
        previous = current
        params = _tighter_budget_params(params)
    end
    error("unreachable propagation run limit")
end

function Base.show(io::IO, solution::PropagationSolution)
    runs = solution.stats === nothing ? "runs not carried" :
        string(length(solution.stats), " runs")
    print(io, "PropagationSolution(λ=", solution.lambda_m, " m, ",
          solution.available, ", ", runs, ")")
end

function Base.show(io::IO, ::MIME"text/plain", solution::PropagationSolution)
    rows = (
        ("lambda_m", solution.lambda_m),
        ("available", solution.available),
        ("fiber", sprint(show, solution.fiber)),
        ("J", solution.J isa NotComputedError ? "not computed" : "2×2 Jones matrix"),
        ("J_dw", solution.J_dw isa NotComputedError ? "not computed" : "2×2 derivative"),
        ("dgd", solution.dgd isa NotComputedError ? "not computed" : solution.dgd),
        ("phase", solution.phase isa NotComputedError ? "not computed" : solution.phase),
        ("runs", solution.stats === nothing ? "not carried" : length(solution.stats)),
    )
    _bifrost_show_full(io, "PropagationSolution", rows)
end
