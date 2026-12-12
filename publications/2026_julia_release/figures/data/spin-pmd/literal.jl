# Literal sinusoidal microbends on a spun fiber, solved in chunks with the standard tools.
#
# A realization is a list of periods. Period p has wavenumber k ~ N(k0, 10%), amplitude
# A ~ N(A0, 30%) (both truncated at zero), and lies in the bend plane θ of its section;
# θ is uniform on [0, 2π) and redrawn every PER_SECTION periods. The curvature of a
# period is κ(s) = A k² sin(k s), represented by N constant-curvature arcs sampled at
# their midpoints, which integrates κ² over the period exactly for N ≥ 3 and gives zero
# net turning, so every period ends along +x with the transported frame unchanged.
# `bend!` measures `axis_angle` from the previous bend's plane, so each arc is given the
# change of plane from the arc before it.
#
# A chunk is a run of whole periods solved as its own fiber. FiberModel starts the spin
# angle at zero, so a chunk that begins at arc length s0 (spin angle φ0 = ξ s0) is built
# with its bend planes shifted by -φ0 and its lab-basis J and J_dw are rotated by φ0
# about the propagation axis. `check_chunks.jl` checks this against a single solve.
using Bifrost, Random, Printf, LinearAlgebra
const dgd = Bifrost.PolarizationMath.dgd   # not exported (the name is reserved for fields)

const T_K = 297.15
const LAMBDA = 1550e-9
const AXIS_RATIO = parse(Float64, get(ENV, "AXIS_RATIO", "1.002"))   # core axis ratio
const XS = SMF28(ellipticity_axis_ratio = AXIS_RATIO)
const SPIN = 2π                           # rad/m, 1 turn/m
const K0 = 2π / 1e-3                      # Λ0 = 1 mm
const SIGMA_K, SIGMA_A = 0.10, 0.30

struct Period
    k::Float64
    A::Float64
    θ::Float64
end
period_length(p::Period) = 2π / p.k

positive_normal(rng, μ, σ) = (x = μ + σ * randn(rng); x > 0 ? x : positive_normal(rng, μ, σ))

"Draw `nperiods` periods; θ is redrawn every `per_section` periods."
function draw_periods(rng, nperiods, A0, per_section)
    periods = Vector{Period}(undef, nperiods)
    θ = 0.0
    for i in 1:nperiods
        (i - 1) % per_section == 0 && (θ = 2π * rand(rng))
        periods[i] = Period(positive_normal(rng, K0, SIGMA_K * K0),
                            positive_normal(rng, A0, SIGMA_A * A0), θ)
    end
    return periods
end

"""
Append one period as `N` midpoint-sampled arcs with bend planes shifted by `shift`.
`previous` is the plane of the last bend appended; the return value is this period's last.
"""
function append_period!(path, p::Period, N, shift, previous)
    ℓ = period_length(p) / N
    for j in 1:N
        κ = p.A * p.k^2 * sin(2π * (j - 0.5) / N)
        plane = p.θ + shift + (κ < 0 ? π : 0.0)
        bend!(path; radius = 1 / abs(κ), angle = ℓ * abs(κ),
              axis_angle = mod(plane - previous, 2π))
        previous = plane
    end
    return previous
end

rotation(φ) = [cos(φ) -sin(φ); sin(φ) cos(φ)]

"""
Solve `periods` as one fiber whose spin angle at its start is `φ0`, with planes shifted
by `plane_sign * φ0` and the result conjugated by rotation(`rot_sign * φ0`). Returns the
lab-basis J, J_dw, the fiber length and the solution.
"""
function solve_chunk(periods, N; φ0 = 0.0, plane_sign = -1, rot_sign = 1,
                     budgets = OutputBudgets())
    path = PathModel()
    previous = 0.0
    for p in periods
        previous = append_period!(path, p, N, plane_sign * φ0, previous)
    end
    model = FiberModel(path; cross_section = XS, T_ref_K = T_K, spin = SPIN)
    sol = solve(PropagationProblem(model, LAMBDA; quantities = (:J, :J_dw));
                budgets, require_labframe = false)
    R = rotation(rot_sign * φ0)
    J = R * Matrix(sol.J) * R'
    G = R * Matrix(sol.J_dw) * R'
    return J, G, sum(period_length, periods), sol
end

"""
Compose chunks of `chunk_periods` periods: J ← J_c J, J_dw ← J_dw,c J + J_c J_dw.
Returns J, J_dw, total length, and the wall time spent in solves. `on_chunk(n, s, J,
J_dw)` is called after each chunk with the periods and length composed so far.
"""
function solve_chunked(periods, N, chunk_periods; plane_sign = -1, rot_sign = 1,
                       budgets = OutputBudgets(), on_chunk = (n, s, J, G) -> nothing)
    J = Matrix{ComplexF64}(I, 2, 2)
    G = zeros(ComplexF64, 2, 2)
    s0 = 0.0
    seconds = 0.0
    for first in 1:chunk_periods:length(periods)
        last = min(first + chunk_periods - 1, length(periods))
        chunk = view(periods, first:last)
        t = @elapsed Jc, Gc, ℓ, _ = solve_chunk(chunk, N; φ0 = mod(SPIN * s0, 2π),
                                                plane_sign, rot_sign, budgets)
        seconds += t
        J, G = Jc * J, Gc * J + Jc * G
        s0 += ℓ
        on_chunk(last, s0, J, G)
    end
    return J, G, s0, seconds
end

"Stand-in for the same periods: one arc per section with the section's mean κ²."
function solve_standin(periods, per_section; budgets = OutputBudgets())
    path = PathModel()
    previous = 0.0
    for first in 1:per_section:length(periods)
        section = view(periods, first:min(first + per_section - 1, length(periods)))
        ℓ = sum(period_length, section)
        κ2 = sum(p -> p.A^2 * p.k^4 / 2 * period_length(p), section) / ℓ
        bend!(path; radius = 1 / sqrt(κ2), angle = ℓ * sqrt(κ2),
              axis_angle = mod(section[1].θ - previous, 2π))
        previous = section[1].θ
    end
    model = FiberModel(path; cross_section = XS, T_ref_K = T_K, spin = SPIN)
    return solve(PropagationProblem(model, LAMBDA; quantities = (:dgd,)); budgets).dgd
end
