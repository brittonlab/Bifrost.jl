# Adaptive step-doubling diagnostic.
#
# Instrumentation for the propagator's step controller: it mirrors
# `_propagate_interval!` exactly but records every trial step, accepted and
# rejected alike, so the controller's behaviour can be inspected. The
# production solver in `path-integral.jl` is untouched — this is a parallel
# copy of its loop, not a hook into it, so a change here can never alter
# propagation results.
#
# Loaded as part of the opt-in `Bifrost.Plots` submodule (`using
# Bifrost.Plots`); not part of the public library API. It renders nothing
# itself — the records are plain data for a notebook or plotting layer to
# draw. `test/human/test_helper.jl`'s `dh_adaptive_panels` is the current
# consumer.

"""
    StepRecord

One trial step of the adaptive step-doubling controller: the position it was
attempted from, the step size tried, the phase-insensitive error between the
full step and two half steps, the tolerance that error was judged against, and
whether the step was accepted.
"""
struct StepRecord
    s_start::Float64   # position at the start of this trial
    h::Float64         # step size tried
    err_abs::Float64   # phase-insensitive error between full and two-half steps
    tol::Float64       # tolerance threshold at this step
    accepted::Bool
end

"""
    collect_adaptive_steps(K, s0, s1, J0; kwargs...) -> (J_final, records)

Propagate `J0` from `s0` to `s1` under generator `K`, recording every trial
step — accepted and rejected — as a [`StepRecord`](@ref).

Mirrors the production step controller (same error metric, same safety and
growth/shrink factors) without modifying it, so the returned `J_final` matches
an ordinary `_propagate_interval!` over the same interval while `records`
exposes the step history the solver otherwise discards.
"""
function collect_adaptive_steps(
    K,
    s0::Float64,
    s1::Float64,
    J0::AbstractMatrix;
    rtol::Float64 = SolverParams().rtol,
    atol::Float64 = SolverParams().atol,
    h_init::Union{Nothing,Float64} = SolverParams().h_init,
    h_min::Float64 = SolverParams().h_min,
    h_max::Union{Nothing,Float64} = SolverParams().h_max,
    safety::Float64 = SolverParams().safety,
    growth_max::Float64 = SolverParams().growth_max,
    shrink_min::Float64 = SolverParams().shrink_min
)
    s = s0
    J = copy(J0)
    initial = isnothing(h_init) ? max((s1 - s0) / 100, h_min) : h_init
    max_step = isnothing(h_max) ? s1 - s0 : h_max
    h = min(initial, s1 - s0)
    records = StepRecord[]

    while s < s1
        if s1 - s <= h_min
            # The production solver completes a boundary sliver in one step.
            # Record its error estimate while returning that same full step.
            h = s1 - s
            J_full = _exp_cf4_step(K, s, h, J)
            J_half = _exp_cf4_step(K, s, 0.5h, J)
            J_twohalf = _exp_cf4_step(K, s + 0.5h, 0.5h, J_half)
            err_abs = _mcm_pmax(phase_insensitive_error(J_full, J_twohalf))
            scale = max(_mcm_pmax(_frobenius_norm(J_twohalf)),
                        _mcm_pmax(_frobenius_norm(J_full)))
            push!(records, StepRecord(s, h, err_abs, atol + rtol * scale, true))
            J = J_full
            break
        end
        h = min(h, s1 - s)
        h >= h_min || throw(StepUnderflowError(s, h, h_min))

        J_full     = _exp_cf4_step(K, s, h, J)
        J_half     = _exp_cf4_step(K, s, 0.5h, J)
        J_twohalf  = _exp_cf4_step(K, s + 0.5h, 0.5h, J_half)

        err_abs = _mcm_pmax(phase_insensitive_error(J_full, J_twohalf))
        scale = max(
            _mcm_pmax(_frobenius_norm(J_twohalf)),
            _mcm_pmax(_frobenius_norm(J_full)),
        )
        tol = atol + rtol * scale

        if err_abs <= tol
            push!(records, StepRecord(s, h, err_abs, tol, true))
            s += h
            J  = J_twohalf
            fac = err_abs == 0.0 ? growth_max :
                  clamp(safety * (tol / err_abs)^(1/5), 1.0, growth_max)
            h = min(h * fac, max_step)
        else
            push!(records, StepRecord(s, h, err_abs, tol, false))
            fac = clamp(safety * (tol / err_abs)^(1/5), shrink_min, 0.5)
            h *= fac
            h >= h_min || throw(StepUnderflowError(s, h, h_min))
        end
    end

    return J, records
end
