# Lossless Jones-matrix propagation and DGD sensitivity integration.
#
# This file provides the numerical propagation layer for callable local Jones
# generators. It advances `dJ/ds = K(s)J` with an adaptive fourth-order commutator-free
# exponential method, respects caller-supplied breakpoints, supports optional lumped
# jumps, and
# integrates the coupled sensitivity system for `G = ∂ωJ`. Fiber-specific wrappers
# obtain `K`, `Kω`, and breakpoints from `fiber-path.jl`; rendering lives above this
# layer in `ext/PlotsRecipesExt.jl`.
#
# The implementation assumes lossless SU(2)-style Jones dynamics and phase-insensitive
# error control.

# Fiber and the generator API come from the FiberPath submodule, in scope via
# the PathIntegral submodule in Bifrost.jl.
#
# The step-controller diagnostic that instruments this loop lives in
# `fiber/adaptive-step-diagnostic.jl`, loaded only by the opt-in `Bifrost.Plots`
# submodule. It is a parallel copy of the loop below rather than a hook into it,
# so instrumenting a run can never change propagation results.

# ----------------------------
# One fourth-order commutator-free exponential step
# ----------------------------

"""
    sinhc(μ)

Return `sinh(μ) / μ` using a Taylor expansion near zero.
"""
function sinhc(μ)
    # The small-μ branch uses the Taylor series; large-μ uses the analytic ratio.
    # Under MCM we cannot branch per-particle, so we reduce |μ| to a scalar first.
    # Elementwise arithmetic in both branches lifts through Particles automatically.
    if _mcm_pmax(abs(μ)) < 1e-8
        μ2 = μ * μ
        return 1 + μ2 / 6 + μ2 * μ2 / 120 + μ2 * μ2 * μ2 / 5040
    end
    return sinh(μ) / μ
end

"""
    exp_jones_generator(A)

Return the closed-form exponential of a `2×2` Jones generator.

For an exactly traceless matrix `A`, Cayley-Hamilton gives `A^2 = -det(A) I`, so

`exp(A) = cosh(μ) I + sinh(μ)/μ * A`, where `μ^2 = -det(A)`.

This implementation also removes any tiny numerical trace drift by factoring out
`exp(tr(A)/2)` and applying the closed form to the centered traceless part.

Accepts any 2×2 AbstractMatrix with a Complex eltype and returns a static 2×2
(`SMatrix`); lifts elementwise through MCM Particles entries.
"""
function exp_jones_generator(A::AbstractMatrix)
    @assert size(A) == (2, 2) "exp_jones_generator expects a 2x2 matrix"

    halftr = 0.5 * (A[1, 1] + A[2, 2])

    b11 = A[1, 1] - halftr
    b12 = A[1, 2]
    b21 = A[2, 1]
    b22 = A[2, 2] - halftr

    μ2 = -(b11 * b22 - b12 * b21)
    μ = sqrt(μ2)
    pref = exp(halftr)
    c = cosh(μ)
    s = sinhc(μ)

    T = promote_type(typeof(pref), typeof(c), typeof(s), typeof(b11))
    return SMatrix{2,2,T,4}(pref * (c + s * b11), pref * (s * b21),
                            pref * (s * b12), pref * (c + s * b22))
end

# The step's two Gauss–Legendre nodes, as fractions of the step, and its two weights.
const _CF4_NODES = (0.5 - sqrt(3) / 6, 0.5 + sqrt(3) / 6)
const _CF4_WEIGHTS = (0.25 - sqrt(3) / 6, 0.25 + sqrt(3) / 6)

"""
    _exp_cf4_step(K, s, h, J)

Advance `J` one fourth-order commutator-free exponential step over `[s, s + h]`:

    J ← exp(h·(α₁K₁ + α₂K₂)) · exp(h·(α₂K₁ + α₁K₂)) · J,

with `Kᵢ = K(s + cᵢh)` at the Gauss–Legendre nodes `c = 1/2 ∓ √3/6` and weights
`α = 1/4 ∓ √3/6`: the two-exponential commutator-free Magnus method of fourth order
([bibkey:blanes2006a](@cite), Example 1, Eq. 43; test/test_solver_convergence.jl
measures the order). Each factor is the closed-form [`exp_jones_generator`](@ref), so the
step stays unitary and lifts through MCM `Particles`; for a constant `K` both factors are
`exp(hK/2)` and the step is exact.

`K` must return a `2×2` local Jones generator. The return value is a static 2×2; for
lanes (`_Lanes`) of `K` and `J` it is the step taken lane by lane.
"""
function _exp_cf4_step(K, s::Float64, h::Float64, J)
    return _cf4_update(K(s + _CF4_NODES[1] * h), K(s + _CF4_NODES[2] * h), h, J)
end

function _cf4_update(K1, K2, h, J)
    α₁, α₂ = _CF4_WEIGHTS
    first = exp_jones_generator(h * (α₂ * K1 + α₁ * K2))
    return _mul22(exp_jones_generator(h * (α₁ * K1 + α₂ * K2)), _mul22(first, J))
end
_cf4_update(K1::_Lanes, K2::_Lanes, h, J::_Lanes) =
    _Lanes(map((a, b, j) -> _cf4_update(a, b, h, j), K1.v, K2.v, J.v))

# `_mul2x2` and `_mul22` are shared by PolarizationMath.

"""
    exp_block_upper_triangular_2x2(hM, hMω) -> (E, F)

Return the blocks of the exponential of the block upper-triangular `4×4` matrix
`[hM hMω; 0 hM]`, which is `[E F; 0 E]`. `E = exp(hM)`, and `F` is the Fréchet derivative
of the exponential at `hM` in the direction `hMω`,

    F = ∫₀¹ exp((1 − τ)·hM) · hMω · exp(τ·hM) dτ.

The coupled sensitivity step uses the pair to advance `(J, G)` together.

Both blocks are closed forms for `2×2` matrices. With `hM = c·I + Ã`, where `c` is half
the trace and `Ã² = μ²·I` (`μ² = −det Ã`), and `B = hMω`,

    F = exp(c) · [φ₀·B + φ₁·(Ã·B + B·Ã) + φ₂·Ã·B·Ã],
    φ₀ = (cosh μ + sinh μ/μ)/2,   φ₁ = sinh μ/(2μ),   φ₂ = (cosh μ − sinh μ/μ)/(2μ²),

from integrating `exp((1 − τ)Ã)·B·exp(τÃ)` with `exp(xÃ) = cosh(xμ)·I + sinh(xμ)/μ·Ã`.
For `|μ| < 1e-4` the coefficients come from their Taylor series. The evaluation is plain
arithmetic, so it lifts through MCM `Particles`; the series branch is chosen once, from
the largest `|μ|` over the particles.
"""
function exp_block_upper_triangular_2x2(hM::AbstractMatrix, hMω::AbstractMatrix)
    @assert size(hM) == (2, 2) && size(hMω) == (2, 2)

    E = exp_jones_generator(hM)

    # Split hM = (half-trace)·I + hM̃, with hM̃ traceless.
    halftr = 0.5 * (hM[1, 1] + hM[2, 2])
    m11 = hM[1, 1] - halftr
    m12 = hM[1, 2]
    m21 = hM[2, 1]
    m22 = hM[2, 2] - halftr

    # μ² = −det(hM̃) ; since hM̃ already carries the h factor, μ is dimensionless.
    μ2 = -(m11 * m22 - m12 * m21)
    μ = sqrt(μ2)

    pref = exp(halftr)
    φ0, φ1, φ2 = _frechet_2x2_coeffs(μ, μ2)

    # F = pref · ( φ0·hMω + φ1·(M̃·hMω + hMω·M̃) + φ2·(M̃·hMω·M̃) )
    # where M̃ = hM - halftr·I (carries the h factor).
    w11, w12, w21, w22 = hMω[1,1], hMω[1,2], hMω[2,1], hMω[2,2]

    # M̃·Mω
    p11, p12, p21, p22 = _mul2x2(m11, m12, m21, m22, w11, w12, w21, w22)
    # Mω·M̃
    q11, q12, q21, q22 = _mul2x2(w11, w12, w21, w22, m11, m12, m21, m22)
    # M̃·Mω·M̃ = (M̃·Mω)·M̃
    r11, r12, r21, r22 = _mul2x2(p11, p12, p21, p22, m11, m12, m21, m22)

    T = promote_type(typeof(pref), typeof(φ0), typeof(w11), typeof(p11))
    F = SMatrix{2,2,T,4}(pref * (φ0 * w11 + φ1 * (p11 + q11) + φ2 * r11),
                         pref * (φ0 * w21 + φ1 * (p21 + q21) + φ2 * r21),
                         pref * (φ0 * w12 + φ1 * (p12 + q12) + φ2 * r12),
                         pref * (φ0 * w22 + φ1 * (p22 + q22) + φ2 * r22))
    return E, F
end

"""
    _frechet_2x2_coeffs(μ, μ2) -> (φ₀, φ₁, φ₂)

Return the coefficients of the closed-form Fréchet derivative in
[`exp_block_upper_triangular_2x2`](@ref),

    φ₀ = (cosh μ + sinh μ/μ)/2,   φ₁ = sinh μ/(2μ),   φ₂ = (cosh μ − sinh μ/μ)/(2μ²),

where `μ2 = μ² = −det Ã`, with `Ã` the traceless part of the step's generator, and `μ` is
its square root. For `|μ| < 1e-4`, where the closed forms divide by a vanishing `μ`, the
coefficients are their Taylor series in `μ²`. The branch is chosen once, from the largest
`|μ|` over MCM `Particles`.
"""
function _frechet_2x2_coeffs(μ, μ2)
    absμ = _mcm_pmax(abs(μ))
    if absμ < 1e-4
        μ4 = μ2 * μ2
        μ6 = μ4 * μ2
        # φ0 = (cosh(μ) + sinhc(μ)) / 2, from
        #   cosh(μ) = 1 + μ²/2 + μ⁴/24 + μ⁶/720 + ...
        #   sinhc(μ) = 1 + μ²/6 + μ⁴/120 + μ⁶/5040 + ...
        #   sum/2   = 1 + μ²·(1/2+1/6)/2 + μ⁴·(1/24+1/120)/2 + μ⁶·(1/720+1/5040)/2
        #           = 1 + μ²/3 + μ⁴/40 + μ⁶/1260
        φ0 = 1 + μ2 / 3 + μ4 / 40 + μ6 / 1260
        # φ1 = sinhc(μ) / 2
        φ1 = (1 + μ2 / 6 + μ4 / 120 + μ6 / 5040) / 2
        # φ2 = (cosh(μ) − sinhc(μ)) / (2 μ²)
        #    = (μ²/2 + μ⁴/24 + μ⁶/720 − μ²/6 − μ⁴/120 − μ⁶/5040) / (2 μ²)
        #    = (μ²·1/3 + μ⁴·(1/24−1/120) + μ⁶·(1/720−1/5040)) / (2 μ²)
        #    = (μ²/3 + μ⁴/30 + μ⁶/840) / (2 μ²)
        #    = (1 + μ²/10 + μ⁴/280) / 6
        φ2 = (1 + μ2 / 10 + μ4 / 280) / 6
    else
        s = sinh(μ)
        c = cosh(μ)
        shc = s / μ
        φ0 = (c + shc) / 2
        φ1 = shc / 2
        φ2 = (c - shc) / (2 * μ2)
    end
    return φ0, φ1, φ2
end

"""
    _exp_sensitivity_cf4_step(K, Kω, s, h, J, G)

Advance `(J, G)` one fourth-order commutator-free step over `[s, s + h]`: the step of
`_exp_cf4_step` applied to the coupled system `d/ds [G; J] = A·[G; J]` with the
4×4 block-upper-triangular generator

    A = [ K   Kω ]
        [ 0   K  ]

each factor exponentiated in closed form by `exp_block_upper_triangular_2x2`. Lanes
(`_Lanes`) step lane by lane. The motivation for avoiding
`LinearAlgebra.exp` on the 4×4 matrix is MCM compatibility: the generic Padé
approximation relies on operations (`typemax`, `isfinite` on matrix norms,
pivoting) that do not lift through `Particles`.  The closed form is also
faster and more accurate than the generic Padé even for pure Float64 inputs.
"""
function _exp_sensitivity_cf4_step(K, Kω, s::Float64, h::Float64, J, G)
    s1, s2 = s + _CF4_NODES[1] * h, s + _CF4_NODES[2] * h
    return _cf4_sensitivity_update(K(s1), K(s2), Kω(s1), Kω(s2), h, J, G)
end

function _cf4_sensitivity_update(K1, K2, Kω1, Kω2, h, J, G)
    α₁, α₂ = _CF4_WEIGHTS
    J1, G1 = _sensitivity_update(α₂ * K1 + α₁ * K2, α₂ * Kω1 + α₁ * Kω2, h, J, G)
    return _sensitivity_update(α₁ * K1 + α₂ * K2, α₁ * Kω1 + α₂ * Kω2, h, J1, G1)
end

function _cf4_sensitivity_update(K1::_Lanes, K2::_Lanes, Kω1::_Lanes, Kω2::_Lanes, h,
                                 J::_Lanes, G::_Lanes)
    JG = map((a, b, aω, bω, j, g) -> _cf4_sensitivity_update(a, b, aω, bω, h, j, g),
             K1.v, K2.v, Kω1.v, Kω2.v, J.v, G.v)
    return _Lanes(first.(JG)), _Lanes(last.(JG))
end

"""
    _sensitivity_update(M, Mω, h, J, G) -> (E·J, E·G + F·J)

Apply one exponential factor of the sensitivity step, of length `h`, to the Jones matrix
`J` and its derivative `G` with respect to angular frequency. The factor is

    exp(h·[M Mω; 0 M]) = [E F; 0 E],

with `E` and `F` from [`exp_block_upper_triangular_2x2`](@ref), and the return value is
the updated pair `(E·J, E·G + F·J)`. In the fourth-order step, `M` and `Mω` are the
weighted sums of the generator and of its angular-frequency derivative at the step's two
nodes.
"""
function _sensitivity_update(M, Mω, h, J, G)
    E, F = exp_block_upper_triangular_2x2(h * M, h * Mω)
    return _mul22(E, J), _mul22(E, G) + _mul22(F, J)
end

# ----------------------------
# Matrix error metric
# Global phase insensitive
# ----------------------------

"""
    phase_insensitive_error(A, B)

Return the Frobenius error between two matrices after removing global phase.

The best common phase is chosen by [`align_global_phase`](@ref).
"""
function phase_insensitive_error(A::AbstractMatrix, B::AbstractMatrix)
    # Under MCM, opnorm of a Particles-entry matrix hits LinearAlgebra code paths
    # that don't lift (e.g. typemax); fall back to a Frobenius norm, which is
    # just arithmetic and lifts elementwise.
    return _frobenius_norm(A - align_global_phase(A, B) * B)
end

phase_insensitive_error(A::_Lanes, B::_Lanes) =
    _Lanes(map(phase_insensitive_error, A.v, B.v))

_frobenius_norm(M::AbstractMatrix) = sqrt(sum(abs2, M))
# A 2×2 in column order, the order `sum` takes a `Matrix`.
_frobenius_norm(M::SMatrix{2,2}) =
    sqrt(((abs2(M[1, 1]) + abs2(M[2, 1])) + abs2(M[1, 2])) + abs2(M[2, 2]))
_frobenius_norm(M::_Lanes) = _Lanes(map(_frobenius_norm, M.v))

# Smallest positive Float64. Nudges α off the origin so ϕ = α/|α| stays a
# finite, unit-magnitude phase even where A and B are exactly Frobenius-
# orthogonal for one MCM particle. A per-particle branch is not an option here
# (MCM forbids per-particle conditionals — see AGENTS.md), so the regularization
# has to be an unconditional elementwise nudge instead: negligible against any
# O(1)-scale Jones-matrix overlap, and exactly recovering ϕ = 1 when α is bit-
# exact zero — the same fallback a degenerate-overlap branch would choose, since
# ‖A - ϕB‖_F does not depend on the unit phase ϕ picked when tr(B'A) = 0.
const _PHASE_ALIGN_ε = floatmin(Float64)

"""
    align_global_phase(A, B)

Return the unit complex phase that best aligns `B` to `A` in Frobenius inner product.

Minimizing `‖A - ϕB‖_F` over unit `ϕ` gives `ϕ = tr(B' * A) / abs(tr(B' * A))`; note the
argument order in the trace, `B' * A` rather than `A' * B`.
"""
function align_global_phase(A::AbstractMatrix, B::AbstractMatrix)
    α = _trace_adjoint_product(B, A) + _PHASE_ALIGN_ε
    return α / abs(α)
end

# tr(B' * A), as a 2×2 `B' * A` forms it: the two diagonal entries, each a plain
# two-term sum, then their sum. Written out for a static 2×2, whose `muladd`
# product the compiler fuses or not by context.
_trace_adjoint_product(B::AbstractMatrix, A::AbstractMatrix) = tr(B' * A)
_trace_adjoint_product(B::SMatrix{2,2}, A::SMatrix{2,2}) =
    (conj(B[1, 1]) * A[1, 1] + conj(B[2, 1]) * A[2, 1]) +
    (conj(B[1, 2]) * A[1, 2] + conj(B[2, 2]) * A[2, 2])

"""
    sensitivity_phase_insensitive_error(J_ref, G_ref, J_cmp, G_cmp)

Return the pair `(errJ, errG)` of Frobenius errors for coupled Jones and sensitivity
matrices, each in the unit of its matrix.

The comparison removes the global phase determined by `J_ref` and `J_cmp` from both
differences. For uncertain inputs, each error is the largest over the samples.
"""
function sensitivity_phase_insensitive_error(
    J_ref::AbstractMatrix,
    G_ref::AbstractMatrix,
    J_cmp::AbstractMatrix,
    G_cmp::AbstractMatrix
)
    errJ, errG = _sensitivity_errors(J_ref, G_ref, J_cmp, G_cmp)
    return _mcm_pmax(errJ), _mcm_pmax(errG)
end

function sensitivity_phase_insensitive_error(J_ref::_Lanes, G_ref::_Lanes,
                                             J_cmp::_Lanes, G_cmp::_Lanes)
    e = map(_sensitivity_errors, J_ref.v, G_ref.v, J_cmp.v, G_cmp.v)
    return _mcm_pmax(_Lanes(first.(e))), _mcm_pmax(_Lanes(last.(e)))
end

# The J and G errors after removing the global phase `J_ref` and `J_cmp` share.
function _sensitivity_errors(J_ref, G_ref, J_cmp, G_cmp)
    ϕ = align_global_phase(J_ref, J_cmp)
    return _frobenius_norm(J_ref - ϕ * J_cmp), _frobenius_norm(G_ref - ϕ * G_cmp)
end

# ----------------------------
# Adaptive step-doubling on one smooth interval
# ----------------------------

"""
    PropagatorStats(accepted_steps, rejected_steps)

Record adaptive step counts for one smooth propagation interval.
"""
struct PropagatorStats
    accepted_steps::Int
    rejected_steps::Int
end

"""
    SolverParams(; rtol, atol, atol_J_dw, h_init, h_max, h_min, safety, growth_max,
                 shrink_min, warm_start)

Hold the adaptive step-doubling controls of one propagation run: the tolerances, the
initial and maximum step sizes, the minimum-step guard, the step-size update limits, and
how an interval starts.
[`solve`](@ref solve(::PropagationProblem)) derives them from the
[`OutputBudgets`](@ref) and records them in each [`PropagationRun`](@ref) and as
`PropagationSolution.params`; a field it does not set keeps the default below.

`h_init` and `h_max` default to `nothing`, meaning "derive from the interval":
the first step of a run becomes `max((s1 - s0) / 100, h_min)` on its first interval, and
the maximum step `s1 - s0` on each interval. Pass a `Float64` to override either one.
With `warm_start = true`, every later interval starts from the step the previous one
ended on, cut to its own length; with `false`, every interval starts as the first does.

A warm start spends no steps relearning the step size at each breakpoint, but begins an
interval with a step sized for the previous one. A narrow feature inside an interval that
its segment does not declare as a breakpoint can then fall between the first step's
samples, and the step-doubling estimate does not see it.

All fields are solver controls and never carry uncertainty, so this
struct sits outside the MCM contract; `MonteCarloMeasurements.Particles` live
only on the physical inputs.

The default `atol_J_dw` suits generators in natural units, where `J_dw` is of order one.
For a fiber, `J_dw` is in seconds, about 1e-13 s, and `solve` sets `atol_J_dw` from
`OutputBudgets.J_dw`.

Default values:

| Field        | Default   | Meaning                                  |
| ------------ | --------- | ---------------------------------------- |
| `rtol`       | `1e-9`    | relative tolerance                       |
| `atol`       | `1e-12`   | absolute tolerance on `J`                |
| `atol_J_dw`  | `atol`    | absolute tolerance on `J_dw`, in its unit |
| `h_init`     | `nothing` | first step of a run (`nothing` → `max((s1-s0)/100, h_min)`) |
| `h_max`      | `nothing` | maximum step (`nothing` → `s1-s0`)       |
| `h_min`      | `1e-12`   | minimum step (underflow guard)           |
| `safety`     | `0.9`     | step-update safety factor                |
| `growth_max` | `2.0`     | maximum step growth on accept            |
| `shrink_min` | `0.2`     | minimum step shrink on reject            |
| `warm_start` | `true`    | start each interval from the previous step |
"""
Base.@kwdef struct SolverParams
    rtol::Float64                  = 1e-9
    atol::Float64                  = 1e-12
    atol_J_dw::Float64             = atol
    h_init::Union{Nothing,Float64} = nothing   # first interval: max((s1 - s0) / 100, h_min)
    h_max::Union{Nothing,Float64}  = nothing   # nothing → s1 - s0
    h_min::Float64                 = 1e-12
    safety::Float64                = 0.9
    growth_max::Float64            = 2.0
    shrink_min::Float64            = 0.2
    warm_start::Bool               = true
end

"""
    StepUnderflowError(s, h, h_min)

The adaptive step size `h` fell below `h_min` at arc length `s` (all in m): the step
controller cannot meet its tolerance there. The fiber layer adds the failing segment (see
[`FiberStepUnderflowError`](@ref)).
"""
struct StepUnderflowError <: Exception
    s::Float64
    h::Float64
    h_min::Float64
end

Base.showerror(io::IO, e::StepUnderflowError) =
    print(io, "StepUnderflowError: step size fell below h_min = ", e.h_min, " m at s = ",
          e.s, " m")

"""
    _propagate_interval!(K, s0, s1, J0; params = SolverParams(), h_start = nothing)

Propagate `dJ/ds = K(s) * J` over one smooth interval.

The method is fourth-order commutator-free exponential step doubling
(`_exp_cf4_step`) with `phase_insensitive_error`.
Step controls and tolerances are carried by `params::SolverParams`. The first step is
`h_start`, or the cold start of `params.h_init` for `nothing` or `params.warm_start =
false`, cut to the interval. It returns `(J_final, stats, h_next)`, where `stats` is a
`PropagatorStats` for the interval and `h_next` the step the controller asked for last,
before the interval's end cut it: the `h_start` of the interval that follows. `J0` is
left unchanged. `J0` is a 2×2 matrix, and `J_final` is an `SMatrix` when `J0` is one
and a `Matrix` otherwise; or lanes (`_Lanes`) of static 2×2s advanced through one shared
step sequence, for a `K` whose value is lanes too.
"""
function _propagate_interval!(
    K::TK,
    s0::Float64,
    s1::Float64,
    J0;
    params::SolverParams = SolverParams(),
    h_start::Union{Nothing,Float64} = nothing
) where {TK}
    # `K` is only handed on to the step, and Julia does not specialize a method on a
    # `Function` argument it never calls. `TK` forces the specialization, so the loop
    # reaches the step without dynamic dispatch. On a 2×2 state, a step then allocates
    # nothing.
    rtol = params.rtol
    atol = params.atol
    h_min = params.h_min
    safety = params.safety
    growth_max = params.growth_max
    shrink_min = params.shrink_min
    h_max = isnothing(params.h_max) ? (s1 - s0) : params.h_max

    s = s0
    J = _jones_state(J0)
    h = _first_step(params, h_start, s0, s1)
    h_next = h

    accepted = 0
    rejected = 0

    while s < s1
        # Boundary endgame: the last accepted step routinely lands within h_min of
        # s1 (the clamp below hands out exactly the remaining sliver), so a
        # remaining interval at or below the step floor is normal termination, not
        # a controller failure. Integrate it in one exact final step — over ≤ h_min
        # metres the step's local error is far below machine precision —
        # and finish. h_min continues to guard genuine error-controller death
        # spirals via the check in the rejection branch.
        if s1 - s <= h_min
            J = _exp_cf4_step(K, s, s1 - s, J)
            accepted += 1
            break
        end
        h_next = h
        h = min(h, s1 - s)
        h >= h_min || throw(StepUnderflowError(s, h, h_min))

        # one full step
        J_full = _exp_cf4_step(K, s, h, J)

        # two half steps
        J_half = _exp_cf4_step(K, s, 0.5h, J)
        J_twohalf = _exp_cf4_step(K, s + 0.5h, 0.5h, J_half)

        # Collapse the error metric to a scalar (see _mcm_pmax).
        err_abs = _mcm_pmax(phase_insensitive_error(J_full, J_twohalf))
        scale = max(
            _mcm_pmax(_frobenius_norm(J_twohalf)),
            _mcm_pmax(_frobenius_norm(J_full)),
        )
        tol = atol + rtol * scale

        if err_abs <= tol
            # accept better solution
            s += h
            J = J_twohalf
            accepted += 1

            # the step is 4th order: the step-doubling estimate is O(h^5)
            if err_abs == 0.0
                fac = growth_max
            else
                fac = safety * (tol / err_abs)^(1/5)
                fac = clamp(fac, 1.0, growth_max)
            end
            h = min(h * fac, h_max)
        else
            rejected += 1
            fac = safety * (tol / err_abs)^(1/5)
            fac = clamp(fac, shrink_min, 0.5)
            h *= fac
            h >= h_min || throw(StepUnderflowError(s, h, h_min))
        end
    end

    return _jones_result(J0, J), PropagatorStats(accepted, rejected), h_next
end

# The step the controller holds on entering [s0, s1]: the step carried in from the previous
# interval, or the cold start of a run's first interval, `params.h_init` or a hundredth of
# the interval. The loop cuts it to the interval, so an interval narrower than `h_min`
# hands this step on as `h_next`, not its own sub-floor width.
function _first_step(params::SolverParams, h_start, s0, s1)
    params.warm_start && h_start !== nothing && return h_start
    return something(params.h_init, max((s1 - s0) / 100, params.h_min))
end

# The solver steps a static 2×2 (or lanes of them) and hands the state back as an
# `SMatrix` for an `SMatrix` `J0`, and as a `Matrix` for any other matrix.
_jones_state(J::AbstractMatrix) = SMatrix{2,2}(J)
_jones_state(J::_Lanes) = J
_jones_result(J0::AbstractMatrix, J) = Matrix(J)
_jones_result(J0::SMatrix, J) = J
_jones_result(J0::_Lanes, J) = J

# The zero sensitivity matching a Jones state.
_zero_sensitivity(J::AbstractMatrix) = zeros(eltype(J), 2, 2)
_zero_sensitivity(J::_Lanes) = _Lanes([zero(m) for m in J.v])

"""
    _propagate_interval_sensitivity!(K, Kω, s0, s1, J0; G0, params = SolverParams(),
                                     h_start = nothing)

Propagate the coupled Jones and angular-frequency sensitivity system over one interval.

The equations are `dJ/ds = K(s) * J` and `dG/ds = Kω(s) * J + K(s) * G`. Step
controls and `h_start` are as for `_propagate_interval!`. A step is accepted when the
error of `J` is within `atol + rtol·‖J‖` and the error of `G` within
`atol_J_dw + rtol·‖G‖`. The function returns `(J_final, G_final, stats, h_next)` and
leaves both initial values unchanged; they are 2×2 matrices or lanes, as for
`_propagate_interval!`.
"""
function _propagate_interval_sensitivity!(
    K::TK,
    Kω::TKω,
    s0::Float64,
    s1::Float64,
    J0;
    G0 = _zero_sensitivity(J0),
    params::SolverParams = SolverParams(),
    h_start::Union{Nothing,Float64} = nothing
) where {TK,TKω}
    # `TK` and `TKω` specialize the loop on the generators, as in `_propagate_interval!`.
    rtol = params.rtol
    atol = params.atol
    atol_J_dw = params.atol_J_dw
    h_min = params.h_min
    safety = params.safety
    growth_max = params.growth_max
    shrink_min = params.shrink_min
    h_max = isnothing(params.h_max) ? (s1 - s0) : params.h_max

    s = s0
    J = _jones_state(J0)
    G = _jones_state(G0)
    h = _first_step(params, h_start, s0, s1)
    h_next = h

    accepted = 0
    rejected = 0

    while s < s1
        # Boundary endgame — same rule as `_propagate_interval!`: a remaining sliver
        # at or below h_min is normal termination; take one exact final step.
        if s1 - s <= h_min
            J, G = _exp_sensitivity_cf4_step(K, Kω, s, s1 - s, J, G)
            accepted += 1
            break
        end
        h_next = h
        h = min(h, s1 - s)
        h >= h_min || throw(StepUnderflowError(s, h, h_min))

        J_full, G_full = _exp_sensitivity_cf4_step(K, Kω, s, h, J, G)

        J_half, G_half = _exp_sensitivity_cf4_step(K, Kω, s, 0.5h, J, G)
        J_twohalf, G_twohalf = _exp_sensitivity_cf4_step(K, Kω, s + 0.5h, 0.5h, J_half,
                                                         G_half)

        # J and G each meet a tolerance in their own unit, J's as in `_propagate_interval!`.
        # The quantity with less headroom sets the next step. A zero error is tested first
        # because its tolerance may be zero too, and 0/0 would poison the step size.
        errJ, errG = sensitivity_phase_insensitive_error(J_full, G_full,
                                                         J_twohalf, G_twohalf)
        tolJ = atol + rtol * max(_mcm_pmax(_frobenius_norm(J_twohalf)),
                                 _mcm_pmax(_frobenius_norm(J_full)))
        tolG = atol_J_dw + rtol * max(_mcm_pmax(_frobenius_norm(G_twohalf)),
                                      _mcm_pmax(_frobenius_norm(G_full)))
        headroom = min(errJ == 0.0 ? Inf : tolJ / errJ, errG == 0.0 ? Inf : tolG / errG)

        if errJ <= tolJ && errG <= tolG
            s += h
            J = J_twohalf
            G = G_twohalf
            accepted += 1
            fac = clamp(safety * headroom^(1/5), 1.0, growth_max)
            h = min(h * fac, h_max)
        else
            rejected += 1
            fac = clamp(safety * headroom^(1/5), shrink_min, 0.5)
            h *= fac
            h >= h_min || throw(StepUnderflowError(s, h, h_min))
        end
    end

    return _jones_result(J0, J), _jones_result(G0, G), PropagatorStats(accepted, rejected),
           h_next
end

# ----------------------------
# Domain decomposition with optional jump matrices
# ----------------------------

"""
    _propagate_piecewise(K, breaks; jumps = Dict(), J0 = I, verbose = true,
                         params = SolverParams())

Propagate `dJ/ds = K(s) * J` across breakpoint-delimited smooth intervals.

`breaks` must be sorted and defines intervals `[breaks[i], breaks[i + 1]]`.
`jumps` may contain lumped Jones matrices applied immediately after reaching a
breakpoint. `params::SolverParams` is forwarded to `_propagate_interval!`, and each
interval after the first starts from the step the previous one ended on.

Return `(J_final, stats_per_interval)`.
"""
function _propagate_piecewise(
    K,
    breaks::AbstractVector{<:Real};
    jumps::AbstractDict = Dict{Float64, Matrix{ComplexF64}}(),
    J0 = Matrix{ComplexF64}(I, 2, 2),
    verbose::Bool = true,
    params::SolverParams = SolverParams()
)
    @assert issorted(breaks)
    J = copy(J0)
    stats = PropagatorStats[]
    n = length(breaks) - 1
    t_start = time()
    s_done = 0.0
    h = nothing

    for i in 1:n
        sL = _mcm_pmax(breaks[i])
        sR = _mcm_pmax(breaks[i+1])

        J, st, h = _propagate_interval!(K, sL, sR, J; params = params, h_start = h)
        push!(stats, st)
        s_done += sR - sL
        verbose && _print_progress("propagate_piecewise", i, n, s_done, t_start)

        if haskey(jumps, sR)
            J = jumps[sR] * J
        end
    end

    if verbose
        println(stderr)
    end

    return J, stats
end

# One progress line on stderr, rewritten in place: interval `i` of `n`, and the metres
# per second since `t_start`.
function _print_progress(label, i, n, s_done, t_start)
    elapsed = time() - t_start
    rate = elapsed > 0 ? s_done / elapsed : 0.0
    @printf(stderr, "\r  %s: interval %d/%d (%.1f%%)  %.2f m/s  ", label, i, n,
            100.0 * i / n, rate)
end

function _assert_deterministic_wavelength(λ_m)
    _mcm_is_particles(λ_m) && throw(ArgumentError(
        "λ_m is always deterministic and cannot be Particles; uncertainty " *
        "lives on the model (FiberModel). First-order wavelength sensitivity " *
        "is carried analytically by G = ∂ωJ; for larger excursions sweep a " *
        "vector of deterministic wavelengths."))
    return nothing
end

"""
    _propagate_piecewise_sensitivity(K, Kω, breaks; jumps = Dict(),
                                     jump_omegas = Dict(), J0 = I, G0 = 0,
                                     verbose = true, params = SolverParams())

Propagate the coupled Jones and angular-frequency sensitivity system across intervals.

The equations are `dJ/ds = K(s) * J` and `dG/ds = Kω(s) * J + K(s) * G`.
`jumps` are lumped Jones matrices applied after breakpoints, and `jump_omegas`
are their angular-frequency derivatives. `params::SolverParams` is forwarded to
`_propagate_interval_sensitivity!`, and each interval after the first starts from the
step the previous one ended on.

Return `(J_final, G_final, stats_per_interval)`.
"""
function _propagate_piecewise_sensitivity(
    K,
    Kω,
    breaks::AbstractVector{<:Real};
    jumps::AbstractDict = Dict{Float64, Matrix{ComplexF64}}(),
    jump_omegas::AbstractDict = Dict{Float64, Matrix{ComplexF64}}(),
    J0 = Matrix{ComplexF64}(I, 2, 2),
    G0 = _zero_sensitivity(J0),
    verbose::Bool = true,
    params::SolverParams = SolverParams()
)
    @assert issorted(breaks)
    J = copy(J0)
    G = copy(G0)
    stats = PropagatorStats[]
    n = length(breaks) - 1
    t_start = time()
    s_done = 0.0
    h = nothing

    for i in 1:n
        sL = _mcm_pmax(breaks[i])
        sR = _mcm_pmax(breaks[i+1])

        J, G, st, h = _propagate_interval_sensitivity!(
            K, Kω, sL, sR, J; G0 = G, params = params, h_start = h,
        )
        push!(stats, st)
        s_done += sR - sL
        verbose && _print_progress("propagate_piecewise_sensitivity", i, n, s_done, t_start)

        if haskey(jumps, sR)
            J_pre = J
            G_pre = G
            J_jump = jumps[sR]
            G_jump = haskey(jump_omegas, sR) ? jump_omegas[sR] : zeros(eltype(J_pre), 2, 2)
            J = J_jump * J_pre
            G = G_jump * J_pre + J_jump * G_pre
        end
    end

    if verbose
        println(stderr)
    end

    return J, G, stats
end

"""
    pmd_generator(J, G; hermitianize = true)

Compute the PMD generator `H = -im * (J \\ G)`.

Set `hermitianize = true` to replace `H` by `(H + H') / 2`, which suppresses
small numerical anti-Hermitian drift before DGD extraction.

For the `2×2` case the `J \\ G` solve uses a comparison-free closed form
(`_solve_2x2`), so the generator lifts through MCM `Particles`; larger matrices
fall back to the generic `\\` (Float64 paths only).
"""
function pmd_generator(J::AbstractMatrix, G::AbstractMatrix; hermitianize::Bool = true)
    JinvG = size(J) == (2, 2) ? _solve_2x2(J, G) : J \ G
    H = -1im * JinvG
    if hermitianize
        H = 0.5 * (H + H')
    end
    return H
end

# Common-mode (polarization-averaged) phase ∫β_mean ds is a scalar path integral
# over the reference-coordinate cells, not a Jones propagation, so it lives with the
# fiber's common-mode physics in `fiber-path.jl` (`common_mode_phase`,
# `β_shift_common_mode`). DGD above captures the *difference* between the two
# polarization modes; the common-mode average is intentionally absent from the
# traceless SU(2) generators (a traceless generator drops the polarization-averaged
# propagation constant).
