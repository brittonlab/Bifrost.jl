using Test
using LinearAlgebra
using Bifrost
using Bifrost: TEST_GUARD_ROUNDING
using Bifrost.PathIntegral: _fixed_budget_run, _initial_budget_params
using Bifrost.PathIntegral: _propagate_piecewise, _propagate_piecewise_sensitivity
# The fiber comparison fixes kernel controls; it does not exercise budget refinement.

# End-to-end convergence study for the adaptive step-doubling solver: how small
# rtol and atol must be, and which default to recommend. The study has two halves
# that together answer the question:
#
#   1. Realistic fibers are tolerance-insensitive. A weakly-birefringent
#      step-index fiber built from straights and constant-radius bends has a
#      piecewise-constant generator K(s); the commutator-free exponential step is
#      *exact* for constant K at any step size, so the Jones matrix is identical
#      (to round-off) whether rtol is 1e-4 or 1e-9. The default is therefore
#      already far smaller than such fibers need.
#
#   2. A demanding generator reveals the controller. To actually exercise the
#      tolerance machinery we drive the same propagator with a strong, smooth,
#      non-commuting K(s) (O(1) accumulated rotation, the structure used in
#      test_dgd.jl). There the error tracks rtol as designed, and we confirm the
#      package default (rtol = 1e-9) reaches a documented accuracy target.

const _SX = ComplexF64[0 1; 1 0]
const _SY = ComplexF64[0 -im; im 0]
const _SZ = ComplexF64[1 0; 0 -1]

# Demanding, smooth, non-commuting generator and its angular-frequency
# derivative. Coefficients are O(1) so the accumulated rotation over the domain
# is large and the integrator's local error genuinely depends on the tolerance.
_conv_K(s) = im * (2.0 * sin(3.0 * s)) .* _SX +
             im * (1.5 * cos(2.0 * s)) .* _SY +
             im * 0.8 .* _SZ
_conv_Kω(s) = im * (0.3 * sin(2.0 * s)) .* _SX +
              im * (0.2 * cos(1.5 * s)) .* _SZ
const _CONV_BREAKS = [0.0, 1.0, 2.5, 4.0]   # multi-interval: exercises piecewise

# Recommended-default accuracy targets on the demanding generator. At the package
# default (rtol = 1e-9) the solver reaches ~3e-7 on the Jones matrix and ~1e-7 on
# the DGD; the targets below sit just above those with margin. Update them
# intentionally if the solver or step controller changes.
const _CONV_J_TARGET = 1e-6
const _CONV_DGD_TARGET = 1e-6

# Realistic SMF-like fiber, mirroring test_polarization.jl §1 (smallest example).
const _CONV_XS = StepIndexCrossSection(
    SilicaGermaniaGlass(0.036), SilicaGermaniaGlass(0.0),
    8.2e-6, 125e-6,
)
const _CONV_T_REF = 297.15
const _CONV_λ = 1550e-9

function _conv_fiber()
    sb = PathBuilder()
    straight!(sb; length = 0.5, meta = [Nickname("lead-in")])
    bend!(sb; radius = 0.05, angle = π / 2, meta = [Nickname("90 deg bend")])
    straight!(sb; length = 0.5, meta = [Nickname("lead-out")])
    return Fiber(build(sb); cross_section = _CONV_XS, T_ref_K = _CONV_T_REF)
end

@testset "the step is fourth order (T-PHYSICS)" begin
    # T-PHYSICS: a two-exponential commutator-free step with Gauss–Legendre nodes is a
    # fourth-order method, so with N fixed steps over a smooth, non-commuting generator
    # the global error falls as N⁻⁴: 16× per halving of h. Catches wrong nodes or
    # weights, swapped factors, or the two exponentials applied in the wrong order,
    # each of which leaves at most second order. Reference: the same step with 3 200
    # steps, whose error (~1e-15) is far below the coarsest compared. Tolerance on the
    # observed order: arbitrary, dominated by the next term of the error expansion.
    step = Bifrost.PathIntegral._exp_cf4_step
    function fixed(N)
        J = ComplexF64[1 0; 0 1]
        h = 1.0 / N
        for k in 0:(N - 1)
            J = step(_conv_K, k * h, h, J)
        end
        return J
    end
    J_ref = fixed(3200)
    errs = [phase_insensitive_error(J_ref, fixed(N)) for N in (25, 50, 100, 200)]
    orders = log2.(errs[1:end - 1] ./ errs[2:end])
    @test all(o -> 3.8 < o < 4.3, orders)
end

# A constant K and a Kω that varies, in SI magnitudes: a = 1e-12 s/m, a period of 0.1 m,
# and a length that is not a whole number of periods. `c` scales Kω, as a change in the
# unit of ω does.
const _DW_A, _DW_B, _DW_Ω, _DW_L = 1e-12, 0.73, 2π / 0.1, 1.037
_dw_K(s) = im * _DW_B * _SX
_dw_Kω(c) = s -> c * im * _DW_A * cos(_DW_Ω * s) * _SZ

@testset "J_dw where Kω varies and K does not (T-PHYSICS)" begin
    # T-PHYSICS: K = i·b·σx is constant, so every step is exact for J, and only J_dw's
    # error can ask for a shorter step. From dG/ds = Kω·J + K·G with G(0) = 0, variation of
    # constants gives G(L) = ∫₀ᴸ exp(K(L−s))·Kω(s)·exp(Ks) ds. σx anticommutes with σz, so
    # exp(K(L−s))·σz·exp(Ks) = exp(K(L−2s))·σz, and with exp(Kt) = cos(bt)·I + i·sin(bt)·σx,
    #     G(L) = i·a·(C·I + i·S·σx)·σz,
    #     C = ∫₀ᴸ cos(Ωs)·cos(b(L−2s)) ds,   S = ∫₀ᴸ cos(Ωs)·sin(b(L−2s)) ds.
    # Requirement: the default output budget, OutputBudgets().J_dw = 0.1 fs, at the
    # controls `solve` derives from it. Catches a controller that never tests J_dw.
    a, b, Ω, L = _DW_A, _DW_B, _DW_Ω, _DW_L
    params = _initial_budget_params(OutputBudgets(), true)
    _, G, _ = _propagate_piecewise_sensitivity(_dw_K, _dw_Kω(1.0), [0.0, L];
                                               verbose = false, params)
    # ∫₀ᴸ cos(p·s + q) ds and ∫₀ᴸ sin(p·s + q) ds, for p ≠ 0.
    ∫cos(p, q) = (sin(p * L + q) - sin(q)) / p
    ∫sin(p, q) = (cos(q) - cos(p * L + q)) / p
    C = (∫cos(Ω - 2b, b * L) + ∫cos(Ω + 2b, -b * L)) / 2
    S = (∫sin(Ω - 2b, b * L) - ∫sin(Ω + 2b, -b * L)) / 2
    G_exact = im * a * (C * I + im * S * _SX) * _SZ
    @test norm(G - G_exact) <= OutputBudgets().J_dw
end

@testset "the step sequence does not depend on the unit of ω (T-GUARDRAIL)" begin
    # T-GUARDRAIL: J_dw = ∂J/∂ω carries the unit of 1/ω. Scaling Kω and `atol_J_dw` by an
    # exact power of two expresses the same problem in another unit of ω, so the steps
    # taken must not change and J_dw must scale exactly. Catches a step controller that
    # compares J_dw's error against a tolerance in J's unit. Fixture: the one above, at
    # the controls the default budgets derive, where J_dw's error limits the step.
    params = _initial_budget_params(OutputBudgets(), true)
    c = 2.0^40
    scaled = SolverParams(; params.rtol, params.atol, atol_J_dw = c * params.atol_J_dw)
    J, G, stats = _propagate_piecewise_sensitivity(_dw_K, _dw_Kω(1.0), [0.0, _DW_L];
                                                   verbose = false, params)
    Jc, Gc, statsc = _propagate_piecewise_sensitivity(_dw_K, _dw_Kω(c), [0.0, _DW_L];
                                                      verbose = false, params = scaled)
    @test statsc == stats
    @test Jc == J
    @test Gc == c * G
end

@testset "solver tolerance convergence" begin
    @testset "realistic fiber is tolerance-insensitive" begin
        # T-SIM-REGRESSION: a piecewise-constant fiber generator integrates
        # exactly, so loosening rtol by five orders of magnitude must not move
        # the Jones matrix. This documents that the default is more than small
        # enough for realistic fibers.
        fiber = _conv_fiber()
        J_loose = _fixed_budget_run(
            fiber, _CONV_λ, false, SolverParams(rtol = 1e-4, atol = 1e-7)).J
        J_tight = _fixed_budget_run(
            fiber, _CONV_λ, false, SolverParams(rtol = 1e-9, atol = 1e-12)).J
        @test phase_insensitive_error(J_tight, J_loose) < TEST_GUARD_ROUNDING
    end

    # Ground-truth reference for the demanding generator, tighter than the sweep.
    ref_params = SolverParams(rtol = 1e-13, atol = 1e-15)
    J_ref, _ = _propagate_piecewise(
        _conv_K, _CONV_BREAKS; verbose = false, params = ref_params,
    )
    Js_ref, G_ref, _ = _propagate_piecewise_sensitivity(
        _conv_K, _conv_Kω, _CONV_BREAKS; verbose = false, params = ref_params,
    )
    dgd_ref = dgd(Js_ref, G_ref)

    # Sweep from loose to tight. atol tracks rtol so the relative term dominates.
    rtols = [1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9, 1e-10]
    j_errs = Float64[]
    dgd_errs = Float64[]
    for rt in rtols
        p = SolverParams(rtol = rt, atol = rt * 1e-3)
        J, _ = _propagate_piecewise(_conv_K, _CONV_BREAKS; verbose = false, params = p)
        Js, G, _ = _propagate_piecewise_sensitivity(
            _conv_K, _conv_Kω, _CONV_BREAKS; verbose = false, params = p,
        )
        push!(j_errs, phase_insensitive_error(J_ref, J))
        push!(dgd_errs, abs(dgd(Js, G) - dgd_ref))
    end

    @testset "errors shrink as tolerance tightens" begin
        # T-SIM-REGRESSION: tightening rtol must improve accuracy. We require a
        # large end-to-end gain and forbid any single tightening step from making
        # the Jones error meaningfully worse. The additive 1e-13 slack absorbs
        # floor noise once the error nears the reference's own truncation level.
        @test j_errs[end] < j_errs[1] / 10
        @test dgd_errs[end] < dgd_errs[1] / 10
        for i in 1:(length(j_errs) - 1)
            @test j_errs[i + 1] <= 2 * j_errs[i] + 1e-13
        end
    end

    @testset "recommended default is small enough" begin
        # T-SIM-REGRESSION: the package default SolverParams() uses rtol = 1e-9.
        # Confirm that default already meets the documented accuracy targets on
        # the demanding generator, so users need not hand-tune tolerances.
        @test SolverParams().rtol == 1e-9
        idx_default = findfirst(==(1e-9), rtols)
        @test idx_default !== nothing
        @test j_errs[idx_default] < _CONV_J_TARGET
        @test dgd_errs[idx_default] < _CONV_DGD_TARGET
    end
end
