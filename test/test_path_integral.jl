using Test
using LinearAlgebra
using Random
using Bifrost
using Bifrost: TEST_GUARD_ROUNDING, TEST_SEED
using Bifrost.PathIntegral: _propagate_interval!, _propagate_piecewise,
                            _propagate_piecewise_sensitivity,
                            _propagate_interval_sensitivity!
using StaticArrays: SMatrix

@testset "adaptive diagnostic matches production controls (T-GUARDRAIL)" begin
    K(s) = ComplexF64[0.3im * sin(s) 0.4 + 0.2im * s;
                      -0.4 + 0.2im * s -0.3im * sin(s)]
    J0 = Matrix{ComplexF64}(I, 2, 2)
    for overrides in (NamedTuple(), (rtol = 1e-7, atol = 1e-10, h_init = 0.1,
                                    h_max = 0.2, safety = 0.8))
        params = SolverParams(; overrides...)
        expected, stats = _propagate_interval!(K, 0.0, 1.0, J0; params)
        actual, records = Bifrost.Plots.collect_adaptive_steps(K, 0.0, 1.0, J0;
                                                               overrides...)
        @test actual ≈ expected rtol = TEST_GUARD_ROUNDING
        @test count(r -> r.accepted, records) == stats.accepted_steps
        @test count(r -> !r.accepted, records) == stats.rejected_steps
    end
    # Force a final interval below h_min; production integrates the sliver once.
    h = (1.0 - 5e-13) / 2
    M = ComplexF64[0.0 -0.7; 0.7 0.0]
    expected, stats = _propagate_interval!(s -> M, 0.0, 1.0, J0;
                                           params = SolverParams(h_init = h, h_max = h))
    actual, records = Bifrost.Plots.collect_adaptive_steps(s -> M, 0.0, 1.0, J0;
                                                           h_init = h, h_max = h)
    @test actual ≈ expected rtol = TEST_GUARD_ROUNDING
    @test count(r -> r.accepted, records) == stats.accepted_steps
end


# Verify the closed-form 4×4 block-upper-triangular exp against LinearAlgebra.exp.
# For A = [M Mω; 0 M] we should have exp(A) = [E F; 0 E] with E = exp(M).
# See docstring of exp_block_upper_triangular_2x2 for the Frechet-derivative closed form.

function reference_block_exp(M::Matrix{ComplexF64}, Mω::Matrix{ComplexF64})
    A = zeros(ComplexF64, 4, 4)
    A[1:2, 1:2] = M
    A[1:2, 3:4] = Mω
    A[3:4, 3:4] = M
    X = exp(A)
    return X[1:2, 1:2], X[1:2, 3:4]
end

@testset "short feature interval uses a valid default first step (T-PHYSICS)" begin
    # Nearby feature points can make the default (s1-s0)/100 less than h_min,
    # even though the interval itself is longer than h_min. Both propagation
    # variants should solve the interval, not report step underflow.
    s0 = 0.0
    s1 = s0 + 8.5e-11
    length_m = s1 - s0
    M = ComplexF64[0.4im 0; 0 -0.4im] / length_m
    Mω = ComplexF64[0.2im 0; 0 -0.2im] / length_m
    expected = exp(M * length_m)

    J, _ = _propagate_piecewise(_ -> M, [s0, s1]; verbose = false)
    @test J ≈ expected rtol = TEST_GUARD_ROUNDING
    J_diagnostic, records = Bifrost.Plots.collect_adaptive_steps(
        _ -> M, s0, s1, Matrix{ComplexF64}(I, 2, 2))
    @test J_diagnostic ≈ J rtol = TEST_GUARD_ROUNDING
    @test !isempty(records) && all(record -> record.accepted, records)
    J, G, _ = _propagate_piecewise_sensitivity(_ -> M, _ -> Mω, [s0, s1]; verbose = false)
    @test J ≈ expected rtol = TEST_GUARD_ROUNDING
    @test G ≈ length_m * Mω * expected rtol = TEST_GUARD_ROUNDING

    # Explicitly supplied controls still retain their previous semantics: an initial step
    # below the floor is a step underflow.
    @test_throws StepUnderflowError _propagate_piecewise(_ -> M, [s0, s1];
        params = SolverParams(h_init = 1e-13), verbose = false)
end

@testset "Frechet 2×2 — closed form matches LinearAlgebra.exp" begin
    Random.seed!(TEST_SEED)
    tol = 1e-10
    fails = 0
    for trial in 1:500
        # Random complex 2×2 matrices with moderate norm so exp is well-conditioned
        M = randn(ComplexF64, 2, 2) * 0.3
        Mω = randn(ComplexF64, 2, 2) * 0.3
        E_ref, F_ref = reference_block_exp(M, Mω)
        E, F = exp_block_upper_triangular_2x2(M, Mω)
        if !(isapprox(E, E_ref; atol = tol, rtol = tol) &&
             isapprox(F, F_ref; atol = tol, rtol = tol))
            fails += 1
        end
    end
    @test fails == 0

    # Edge case: M traceless (halftr = 0)
    M = ComplexF64[0.1 0.2+1im; 0.3-0.5im -0.1]
    Mω = randn(ComplexF64, 2, 2) * 0.3
    E_ref, F_ref = reference_block_exp(M, Mω)
    E, F = exp_block_upper_triangular_2x2(M, Mω)
    @test isapprox(E, E_ref; atol = tol)
    @test isapprox(F, F_ref; atol = tol)

    # Edge case: very small μ (M ≈ c·I + tiny traceless part)
    M = ComplexF64[1e-10 + 0.5 1e-11; 1e-11 1e-10 + 0.5]
    Mω = ComplexF64[0.1 0.2; 0.3 0.4]
    E_ref, F_ref = reference_block_exp(M, Mω)
    E, F = exp_block_upper_triangular_2x2(M, Mω)
    @test isapprox(E, E_ref; atol = tol)
    @test isapprox(F, F_ref; atol = tol)

    # Edge case: M identically zero
    M = zeros(ComplexF64, 2, 2)
    Mω = ComplexF64[1 2; 3 4]
    E_ref, F_ref = reference_block_exp(M, Mω)
    E, F = exp_block_upper_triangular_2x2(M, Mω)
    @test isapprox(E, E_ref; atol = tol)
    @test isapprox(F, F_ref; atol = tol)
end

@testset "Frechet 2×2 — small-μ series equals the closed forms (T-PHYSICS)" begin
    # Integrating exp((1 − τ)Ã)·B·exp(τÃ) with Ã² = μ²·I gives the coefficients
    # φ₀ = (cosh μ + sinh μ/μ)/2, φ₁ = sinh μ/(2μ) and φ₂ = (cosh μ − sinh μ/μ)/(2μ²);
    # below |μ| = 1e-4 the code takes their Taylor series. In 256-bit arithmetic the
    # series must match the closed forms to its first omitted term, at most 1.1e-5·|μ|⁶.
    # Imaginary μ is the su(2) case. Catches a wrong series coefficient: the smallest
    # such error, in φ₀'s μ⁶ term, is 4e-4·|μ|⁶. Tolerance: 1e-4·|μ|⁶, between the two.
    setprecision(BigFloat, 256) do
        for μ in (big"1e-5", big"-3e-5", im * big"2e-5")
            μ2 = μ^2
            φ0, φ1, φ2 = Bifrost.PathIntegral._frechet_2x2_coeffs(μ, μ2)
            shc = sinh(μ) / μ
            tol = 1e-4 * abs(μ)^6
            @test abs(φ0 - (cosh(μ) + shc) / 2) <= tol
            @test abs(φ1 - shc / 2) <= tol
            @test abs(φ2 - (cosh(μ) - shc) / (2μ2)) <= tol
        end
    end
end

# T-GUARDRAIL: phase_insensitive_error/align_global_phase must stay finite when A and B
# are exactly Frobenius-orthogonal (tr(A'B) = 0 bit-exact), not just "close to it". This
# is the degenerate case that used to be special-cased by an ensemble-wide MCM guard; see
# the mixed-ensemble version of this test in test_mcm_correctness.jl.
@testset "phase alignment stays finite at exact Frobenius orthogonality" begin
    A = Matrix{ComplexF64}(I, 2, 2)
    B = ComplexF64[0 1; 1 0]
    @test tr(A' * B) == 0

    ϕ = align_global_phase(A, B)
    @test isfinite(ϕ)
    @test ϕ ≈ 1.0 + 0im

    err = phase_insensitive_error(A, B)
    @test isfinite(err)
    @test err ≈ sqrt(sum(abs2, A - B))
end

@testset "align_global_phase / phase_insensitive_error — B aligns onto A" begin
    # T-GUARDRAIL: align_global_phase(A, B) must return the phase that
    # rotates B onto A, i.e. ϕ = conj(tr(A'B)) / abs(tr(A'B)), not tr(A'B) / abs(tr(A'B)).
    # Counterexample: A = I, B = im*I (B is A with a known +90° global phase). The
    # aligning phase must be ϕ = -im, since (-im)*(im*I) = I = A exactly; the reversed
    # convention ϕ = im gives ϕ*B = -A, a spurious 180° mismatch.
    A = Matrix{ComplexF64}(I, 2, 2)
    B = im * A
    @test align_global_phase(A, B) ≈ -im atol = TEST_GUARD_ROUNDING
    @test phase_insensitive_error(A, B) < TEST_GUARD_ROUNDING

    # General non-scalar case, expected value derived from the physics, not the code:
    # tr(A'B) = tr(A'(cis(θ)A)) = cis(θ)·‖A‖² (a positive real times cis(θ)), so the
    # aligning phase must be cis(-θ) regardless of A's entries.
    θ = π / 3
    A2 = ComplexF64[1 0.3+0.1im; -0.2im 0.9]
    B2 = cis(θ) * A2
    @test align_global_phase(A2, B2) ≈ cis(-θ) atol = TEST_GUARD_ROUNDING
    @test phase_insensitive_error(A2, B2) < TEST_GUARD_ROUNDING
end

@testset "interval endgame — boundary sliver below h_min terminates exactly" begin
    # T-GUARDRAIL: the adaptive walk routinely lands within h_min of the
    # interval end — the boundary clamp hands out exactly the remainder — and that is
    # normal termination, not a controller death spiral. Force the landing
    # deterministically: two fixed accepted steps of (s1 − δ)/2 with δ < h_min leave a
    # δ-sliver that used to trip `@assert h >= h_min`.
    # T-PHYSICS reference: for a constant generator the closed form is J = exp(M·s1),
    # independent of the step sequence.
    δ  = 5e-13                    # below the default h_min = 1e-12
    s1 = 1.0
    a  = (s1 - δ) / 2
    params = SolverParams(h_init = a, h_max = a)

    M = ComplexF64[0.0 -0.7; 0.7 0.0]      # constant anti-Hermitian generator
    J, _ = _propagate_piecewise(s -> M, [0.0, s1]; params, verbose = false)
    @test J ≈ exp(M * s1) rtol = TEST_GUARD_ROUNDING

    # Sensitivity variant. With commuting diagonal M and Mω the closed form is
    # G(s1) = s1·Mω·exp(M·s1) (differentiate J = exp(M(ω)·s) in ω with Mω constant).
    Md  = ComplexF64[0.4im 0.0; 0.0 -0.4im]
    Mωd = ComplexF64[2.0im 0.0; 0.0 -2.0im]
    J2, G2, _ = _propagate_piecewise_sensitivity(s -> Md, s -> Mωd, [0.0, s1];
                                                 params = params, verbose = false)
    @test J2 ≈ exp(Md * s1) rtol = TEST_GUARD_ROUNDING
    @test G2 ≈ s1 * Mωd * exp(Md * s1) rtol = TEST_GUARD_ROUNDING
end

@testset "an interval narrower than h_min hands on a step above the floor (T-GUARDRAIL)" begin
    # A first interval of 1e-14 m, below the default h_min = 1e-12 m, is finished by the
    # endgame. Catches it handing its own width on as the next interval's warm start,
    # which underflows at once. A constant generator makes every step sequence exact to
    # rounding, so the run matches the one without the breakpoint.
    h_min = SolverParams().h_min
    δ = 1e-14
    M = ComplexF64[0.0 -0.7; 0.7 0.0]
    Mω = ComplexF64[2.0im 0.0; 0.0 -2.0im]
    J0 = Matrix{ComplexF64}(I, 2, 2)
    _, _, h_next = _propagate_interval!(s -> M, 0.0, δ, J0)
    @test h_next >= h_min
    _, _, _, h_next = _propagate_interval_sensitivity!(s -> M, s -> Mω, 0.0, δ, J0)
    @test h_next >= h_min

    J, _ = _propagate_piecewise(s -> M, [0.0, δ, 1.0]; verbose = false)
    J_ref, _ = _propagate_piecewise(s -> M, [0.0, 1.0]; verbose = false)
    @test J ≈ J_ref rtol = TEST_GUARD_ROUNDING
    J, G, _ = _propagate_piecewise_sensitivity(s -> M, s -> Mω, [0.0, δ, 1.0];
                                               verbose = false)
    J_ref, G_ref, _ = _propagate_piecewise_sensitivity(s -> M, s -> Mω, [0.0, 1.0];
                                                       verbose = false)
    @test J ≈ J_ref rtol = TEST_GUARD_ROUNDING
    @test G ≈ G_ref rtol = TEST_GUARD_ROUNDING
end

@testset "step underflow is a typed error carrying its coordinates (T-GUARDRAIL)" begin
    σx = ComplexF64[0 1; 1 0]
    σz = ComplexF64[1 0; 0 -1]
    caught(f) = try
        f()
        nothing
    catch err
        err
    end
    # Pre-step check: an initial step already below the floor.
    flat(s) = 0.5im * σx
    err = caught(() -> _propagate_piecewise(flat, [0.0, 1.0];
                                            params = SolverParams(h_init = 1e-6, h_min = 1e-3),
                                            verbose = false))
    @test err isa StepUnderflowError
    @test (err.s, err.h, err.h_min) == (0.0, 1e-6, 1e-3)
    @test sprint(showerror, err) ==
          "StepUnderflowError: step size fell below h_min = 0.001 m at s = 0.0 m"
    # Rejection branch: an axis turning at 1e4 rad/m cannot meet rtol = 1e-12 with steps of
    # at least 1 mm, so rejections drive h below the floor at the interval start.
    sharp(s) = 1e4im * (cos(1e4 * s) * σx + sin(1e4 * s) * σz)
    sharp_ω(s) = 1e-10im * σx
    tight = SolverParams(rtol = 1e-12, atol = 1e-15, h_min = 1e-3)
    for run in (() -> _propagate_piecewise(sharp, [0.0, 1.0]; params = tight,
                                           verbose = false),
                () -> _propagate_piecewise_sensitivity(sharp, sharp_ω, [0.0, 1.0];
                                                       params = tight, verbose = false))
        err = caught(run)
        @test err isa StepUnderflowError
        @test err.s == 0.0 && err.h < err.h_min == 1e-3
    end
    # The opt-in diagnostic copy of the controller throws the same error.
    err = caught(() -> Bifrost.Plots.collect_adaptive_steps(flat, 0.0, 1.0,
                     Matrix{ComplexF64}(I, 2, 2); h_init = 1e-6, h_min = 1e-3))
    @test err isa StepUnderflowError
end

# Bytes one interval solve allocates, once compiled, and the steps it accepts. The type
# parameters specialize these helpers on the generators, as a caller that calls them is.
function _interval_bytes(K::TK, J0, params) where {TK}
    _, stats = _propagate_interval!(K, 0.0, 1.0, J0; params)
    return (@allocated _propagate_interval!(K, 0.0, 1.0, J0; params)), stats.accepted_steps
end
function _interval_bytes(K::TK, Kω::TKω, J0, params) where {TK,TKω}
    _, _, stats = _propagate_interval_sensitivity!(K, Kω, 0.0, 1.0, J0; params)
    bytes = @allocated _propagate_interval_sensitivity!(K, Kω, 0.0, 1.0, J0; params)
    return bytes, stats.accepted_steps
end

@testset "interval kernels allocate nothing per step (T-GUARDRAIL)" begin
    # A tighter tolerance takes more steps of the same generator, so equal byte counts
    # at two tolerances pin a step that allocates nothing. Catches a kernel that reaches
    # its step by dynamic dispatch, which boxes the state and the step size at every
    # step, and a step whose result does not infer.
    σx = SMatrix{2,2,ComplexF64,4}(0, 1, 1, 0)
    σz = SMatrix{2,2,ComplexF64,4}(1, 0, 0, -1)
    K(s) = 2im * (cos(3s) * σx + sin(3s) * σz)
    Kω(s) = 1e-3im * (cos(3s) * σx + sin(3s) * σz)
    J0 = Matrix{ComplexF64}(I, 2, 2)
    loose = SolverParams(rtol = 1e-6, atol = 1e-9)
    tight = SolverParams(rtol = 1e-11, atol = 1e-14)
    for generators in ((K,), (K, Kω))
        bytes_loose, steps_loose = _interval_bytes(generators..., J0, loose)
        bytes_tight, steps_tight = _interval_bytes(generators..., J0, tight)
        @test steps_tight >= 4 * steps_loose
        @test bytes_tight == bytes_loose
    end
end

# A kernel integrates the generator it is handed; it checks no lab ports and enforces no
# output budget, so its matrix is not a lab-frame Jones matrix. Catches a kernel that is
# exported, given a public alias in any submodule, or offered to the Python guest.
@testset "integration kernels stay internal to PathIntegral (T-GUARDRAIL)" begin
    PI = Bifrost.PathIntegral
    kernels = (:_propagate_piecewise, :_propagate_piecewise_sensitivity,
               :_propagate_interval!, :_propagate_interval_sensitivity!,
               :_exp_cf4_step, :_exp_sensitivity_cf4_step)
    submodules = [getfield(Bifrost, n) for n in names(Bifrost; all = true)
                  if isdefined(Bifrost, n) && getfield(Bifrost, n) isa Module &&
                     parentmodule(getfield(Bifrost, n)) === Bifrost &&
                     getfield(Bifrost, n) !== Bifrost]
    @test PI in submodules && Bifrost.Plots in submodules
    guest = Bifrost.python_guest_names(Bifrost, Bifrost.Plots)
    for kernel in kernels
        public = Symbol(chop(String(kernel); head = 1, tail = 0))
        @test parentmodule(getfield(PI, kernel)) === PI
        for mod in (Bifrost, submodules...)
            @test !(kernel in names(mod))
            @test !isdefined(mod, public)
        end
        @test !haskey(guest, String(Bifrost.python_name(kernel)))
        @test !haskey(guest, String(Bifrost.python_name(public)))
    end
end

# A generator with several breakpoint intervals, two of them a few mm long, and a
# rotator. Fixed tolerances, so the step sequence depends on the controller alone.
_ws_K(s) = ComplexF64[0.3im * sin(7s) 2.0 + 0.2im * s; -2.0 + 0.2im * s -0.3im * sin(7s)]
_ws_Kω(s) = ComplexF64[0.1im 0.05s; -0.05s -0.1im]
const _WS_BREAKS = [0.0, 0.45, 0.452, 0.9, 1.6, 1.61, 2.5]
const _WS_JUMPS = Dict(0.9 => ComplexF64[cos(0.4) -sin(0.4); sin(0.4) cos(0.4)])
const _WS_PARAMS = SolverParams(rtol = 1e-9, atol = 1e-12)

function _ws_steps(sensitivity)
    stats = if sensitivity
        last(_propagate_piecewise_sensitivity(_ws_K, _ws_Kω, _WS_BREAKS; jumps = _WS_JUMPS,
                                              verbose = false, params = _WS_PARAMS))
    else
        last(_propagate_piecewise(_ws_K, _WS_BREAKS; jumps = _WS_JUMPS, verbose = false,
                                  params = _WS_PARAMS))
    end
    return [(st.accepted_steps, st.rejected_steps) for st in stats]
end

@testset "step counts per breakpoint interval (T-SIM-REGRESSION)" begin
    # Pins the controller's step sequence across intervals: a change to the first step
    # of an interval, the growth limit or the endgame moves these counts. With `J_dw`
    # integrated, its error sets steps of the first and last intervals.
    @test _ws_steps(false) == [(28, 0), (1, 0), (27, 0), (41, 0), (1, 0), (52, 0)]
    @test _ws_steps(true) == [(30, 0), (1, 0), (27, 0), (41, 0), (1, 0), (53, 0)]
    # The fiber driver, at a loose tolerance no interval reaches.
    isdefined(@__MODULE__, :physical_draw) || include("physical_fixture.jl")
    fiber = solve(physical_model(0.2))
    loose = SolverParams(rtol = 1e-3, atol = 1e-6)
    for sensitivity in (false, true)
        stats = Bifrost.PathIntegral._fixed_budget_run(fiber, 1550e-9, sensitivity,
                                                       loose).stats
        @test (length(stats), sum(st -> st.accepted_steps, stats),
               sum(st -> st.rejected_steps, stats)) == (30, 53, 0)
    end
end

@testset "an interval starts from the step the previous one ended on (T-GUARDRAIL)" begin
    # The step carried out of a 0.45 m interval is longer than the mm-long intervals
    # that follow, so each takes one step. A cold start at interval/100, doubling on
    # every accepted step, would take seven: 1 + 2 + … + 64 = 127 ≥ 100 hundredths.
    steps = _ws_steps(false)
    @test steps[2] == steps[5] == (1, 0)
    # The first interval of a run has no step to carry and keeps the cold start.
    first_stats = last(_propagate_piecewise(_ws_K, [0.0, 0.002, 0.45]; verbose = false,
                                            params = _WS_PARAMS))
    @test (first_stats[1].accepted_steps, first_stats[1].rejected_steps) == (7, 0)
end

@testset "warm_start = false restores the cold start on every interval (T-GUARDRAIL)" begin
    # The counts of the cold start, which started every interval at interval/100: each
    # mm-long interval pays the seven-step ramp again. Catches an opt-out that a driver or
    # a budget refinement drops.
    cold = SolverParams(rtol = _WS_PARAMS.rtol, atol = _WS_PARAMS.atol, warm_start = false)
    stats = last(_propagate_piecewise(_ws_K, _WS_BREAKS; jumps = _WS_JUMPS, verbose = false,
                                      params = cold))
    @test [(st.accepted_steps, st.rejected_steps) for st in stats] ==
          [(28, 0), (7, 0), (28, 0), (42, 0), (7, 0), (53, 0)]
    isdefined(@__MODULE__, :physical_draw) || include("physical_fixture.jl")
    fiber = solve(physical_model(0.2))
    loose = SolverParams(rtol = 1e-3, atol = 1e-6, warm_start = false)
    stats = Bifrost.PathIntegral._fixed_budget_run(fiber, 1550e-9, true, loose).stats
    @test sum(st -> st.accepted_steps, stats) == 210
    problem = PropagationProblem(fiber, 1550e-9; quantities = (:J, :dgd))
    for warm_start in (false, true)
        solution = solve(problem; warm_start)
        @test length(solution.stats) >= 2
        @test all(run -> run.params.warm_start == warm_start, solution.stats)
    end
end
