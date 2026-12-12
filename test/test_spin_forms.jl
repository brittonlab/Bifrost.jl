module SpinFormsTests

using Test
using Bifrost
using Bifrost.PathIntegral: _fixed_budget_run, SolverParams
using MonteCarloMeasurements: Particles

const _SF_FP = Bifrost.FiberPath
const _SF_PG = Bifrost.PathGeometry
const _SF_λ = 1550e-9
const _SF_XS = SMF28(ellipticity_axis_ratio = 1.03, ellipticity_axis_angle = 0.4)
const _SF_PARAMS = SolverParams(rtol = 1e-10, atol = 1e-13)

# The sinusoidal spin `offset + amplitude·sin(wavenumber·m + phase)` spelled with
# parameters of other types than Float64. Each spelling names the same real numbers as
# its Float64 form, `map(Float64, spin)`.
const _SF_SPELLINGS = (
    int_offset = (offset = 2, amplitude = 0.5, wavenumber = 3.0, phase = 0.3),
    zero_phase = (offset = 2.0, amplitude = 0.5, wavenumber = 3.0, phase = 0),
    pi_phase   = (offset = 2.0, amplitude = 0.5, wavenumber = 3.0, phase = π),
    rational   = (offset = 2.0, amplitude = 1 // 2, wavenumber = 3.0, phase = 0.3),
    float32    = (offset = 2.0, amplitude = 0.5, wavenumber = 3.0f0, phase = 0.3),
    bool       = (offset = 2.0, amplitude = true, wavenumber = 3.0, phase = 0.3),
)

# A strained straight, a bend under tension and a helix: every spin-dependent term of
# the material-frame generator, with material and physical coordinates apart.
function _sf_fiber(spin)
    path = PathModel()
    straight!(path; length = 0.4, meta = [MetaAdd(:T_K, -20.0)])
    bend!(path; radius = 0.06, angle = π / 2, axis_angle = 0.3,
          meta = [MetaAdd(:tension, 2.0)])
    helix!(path; radius = 0.05, pitch = 0.03, turns = 0.7)
    return Fiber(FiberModel(path; cross_section = _SF_XS, T_ref_K = 297.15, spin))
end

@testset "a sinusoid spelled with other number types is the same fiber (T-GUARDRAIL)" begin
    # The spellings name the same numbers, and every promotion from them to Float64 is
    # exact, so the fiber is the same to the bit: its breakpoints, spin phase and rate,
    # material-frame generators and Jones matrix. Catches a spelling that changes the
    # rate, its phase or its breakpoints, as a parameter dropped or truncated to an
    # integer would.
    for (name, spin) in pairs(_SF_SPELLINGS)
        f, ref = _sf_fiber(spin), _sf_fiber(map(Float64, spin))
        @testset "$name" begin
            @test fiber_breakpoints(f) == fiber_breakpoints(ref)
            for s in range(0.0, f.s_end; length = 9)
                @test spin_phase(f.path, s) == spin_phase(ref.path, s)
                @test spin_rate(f.path, s) == spin_rate(ref.path, s)
            end
            K̃, K̃_ref = _SF_FP._generator_K_material(f, _SF_λ),
                       _SF_FP._generator_K_material(ref, _SF_λ)
            K̃ω, K̃ω_ref = _SF_FP._generator_Kω_material(f, _SF_λ),
                         _SF_FP._generator_Kω_material(ref, _SF_λ)
            p = f.path
            for c in eachindex(p.seg)
                u = p.u0[c] + 0.37 * p.L0[c]
                @test K̃(u) == K̃_ref(u)
                @test K̃ω(u) == K̃ω_ref(u)
            end
            run, run_ref = _fixed_budget_run(f, _SF_λ, true, _SF_PARAMS),
                           _fixed_budget_run(ref, _SF_λ, true, _SF_PARAMS)
            @test run.J == run_ref.J
            @test run.J_dw == run_ref.J_dw
        end
    end
end

const _SF_SCALAR = _SF_PG._ScalarSinusoid

# Bytes one call of `f` allocates, once compiled.
_sf_allocated(f, u) = (f(u); @allocated f(u))

@testset "the sinusoid is one concrete column entry, not a Function (T-GUARDRAIL)" begin
    # A `Function` subtype collapses the column's union to `Function`, and the rate and
    # phase are then reached through dynamic dispatch. Catches the sinusoid subtyping
    # `Function` again, or the column widening.
    @test !(_SF_PG._SinusoidalSpinRate <: Function)
    @test fieldtype(Path, :spin_rate) ==
          Bifrost._ReadOnlyVector{Union{Nothing, Float64, _SF_SCALAR}}
end

@testset "each sinusoid spelling lands on Float64; K̃ allocates nothing (T-GUARDRAIL)" begin
    # Each spelling is normalized where it is authored, on the PathModel and the
    # PathBuilder route alike, so the model, the built column and the generators see
    # the Float64 sinusoid. Catches a parameter type that escapes normalization: the
    # sinusoid then misses the concrete column, and every call of K̃ allocates
    # (128 B measured before normalization; K̃ω 64 B).
    for (name, spin) in pairs(_SF_SPELLINGS)
        @testset "$name" begin
            path = PathModel()
            straight!(path; length = 0.4)
            model = FiberModel(path; cross_section = _SF_XS, T_ref_K = 297.15, spin)
            pb = PathBuilder()
            spin!(pb; rate = spin)
            straight!(pb; length = 0.4)
            @test model.spin isa _SF_SCALAR
            @test model.path.spin_rates[1] isa _SF_SCALAR
            @test pb.spin_rates[end] isa _SF_SCALAR
            for f in (Fiber(model), Fiber(pb; cross_section = _SF_XS))
                @test f.path.spin_rate[1] isa _SF_SCALAR
                u = 0.37 * f.path.L0[1]
                @test _sf_allocated(_SF_FP._generator_K_material(f, _SF_λ), u) == 0
                @test _sf_allocated(_SF_FP._generator_Kω_material(f, _SF_λ), u) == 0
            end
            # On every row type, K̃ allocates what K does.
            f = _sf_fiber(spin)
            K, Kω = generator_K(f, _SF_λ), generator_Kω(f, _SF_λ)
            K̃ = _SF_FP._generator_K_material(f, _SF_λ)
            K̃ω = _SF_FP._generator_Kω_material(f, _SF_λ)
            for c in eachindex(f.path.seg)
                u = f.path.u0[c] + 0.37 * f.path.L0[c]
                @test _sf_allocated(K̃, u) == _sf_allocated(K, u)
                @test _sf_allocated(K̃ω, u) == _sf_allocated(Kω, u)
            end
        end
    end
end

@testset "Particles sinusoid parameters pass authoring unchanged (T-GUARDRAIL)" begin
    # The MCM contract: normalization coerces deterministic numbers only. Catches a
    # Float64 coercion, or a mean, applied to an uncertain parameter.
    P = Particles([1.0, 2.0, 3.0])
    spin = (offset = P, amplitude = 1 // 2, wavenumber = 3, phase = π)
    path = PathModel()
    straight!(path; length = 0.4)
    pb = PathBuilder()
    spin!(pb; rate = spin)
    model = FiberModel(path; cross_section = _SF_XS, T_ref_K = 297.15, spin)
    for rate in (model.spin, pb.spin_rates[end])
        @test rate.offset === P
        @test (rate.amplitude, rate.wavenumber, rate.phase) === (0.5, 3.0, Float64(π))
    end
end

# A straight under the sinusoid of the probe that found the failure, ahead of the
# lab-frame connector. A phase near zero puts a quarter period near the straight's
# entry; at the wavenumber 20π rad/m, whose quarter period divides the 0.1 m straight,
# a phase near zero also puts one near its exit.
function _sf_edge_fiber(phase, wavenumber)
    path = PathModel()
    straight!(path; length = 0.1)
    labframe!(path)
    spin = (; offset = 0.0, amplitude = 10.0, wavenumber, phase)
    return solve(FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15, spin))
end

const _SF_EDGE_PHASES = (-1e-9, -1e-12, 0.0, 1e-12)
const _SF_EDGE_WAVENUMBERS = (100.0, 20π)

@testset "a spin quarter period beside a segment edge leaves no sliver (T-GUARDRAIL)" begin
    # A phase of −1e−12 rad at 100 rad/m puts a quarter period 1e−14 m past the entry,
    # below the solver's step floor `h_min`, and the first interval then cannot be
    # stepped. Catches a quarter period kept closer to a segment edge than the merge
    # distance, at either end.
    merge_fraction = _SF_PG._SPIN_QUARTER_MERGE_FRACTION
    for k in _SF_EDGE_WAVENUMBERS, phase in _SF_EDGE_PHASES
        f = _sf_edge_fiber(phase, k)
        straight = filter(s -> s <= 0.1, fiber_breakpoints(f))
        quarter_m = (π / 2) / k
        @test first(straight) == 0.0
        @test last(straight) == 0.1
        @test minimum(diff(straight)) >= merge_fraction * quarter_m
    end
end

@testset "a phase beside a quarter period solves and is continuous in it (T-GUARDRAIL)" begin
    # Each phase solves, and the results agree within twice the budgets: each meets its
    # budget, and a phase change δφ ≤ 1e−9 rad turns the material frame by at most
    # 2·amplitude/wavenumber·δφ ≤ 2e−10 rad, which moves J by about that angle and the
    # DGD by a relative 2e−10, both far inside the budgets. Catches the step underflow
    # of a sliver interval at the fiber entry, and a merged quarter period that changes
    # the result.
    budgets = OutputBudgets(J = 1e-6, J_dw = 1e-21)
    for k in _SF_EDGE_WAVENUMBERS
        solutions = map(_SF_EDGE_PHASES) do phase
            problem = PropagationProblem(_sf_edge_fiber(phase, k), _SF_λ;
                                         quantities = (:J, :dgd))
            solve(problem; budgets)
        end
        reference = solutions[findfirst(iszero, _SF_EDGE_PHASES)]
        for solution in solutions
            θ = 4asin(sqrt(sum(abs2, Matrix(solution.J) - Matrix(reference.J))) /
                      (2sqrt(2.0)))
            @test θ <= 2 * budgets.J
            @test abs(solution.dgd - reference.dgd) <= 2 * budgets.J_dw
        end
    end
end

# A callable that is not a `Function`.
struct _SFCallableRate end
(::_SFCallableRate)(m) = 2.0 + m

@testset "a callable spin throws on every route (T-GUARDRAIL)" begin
    # Spin is a constant or the named sinusoid. Catches a route that stores a callable,
    # which no projection, breakpoint scan or phase integral handles.
    path = PathModel()
    straight!(path; length = 0.4)
    for rate in (m -> 2.0 + m, sin, _SFCallableRate())
        pb = PathBuilder()
        err = try spin!(pb; rate); nothing catch e; e end
        @test err isa ArgumentError
        @test startswith(err.msg, "spin!: rate must be")
        @test pb.spin_rates == [nothing]
        err = try
            FiberModel(path; cross_section = _SF_XS, T_ref_K = 297.15, spin = rate)
            nothing
        catch e
            e
        end
        @test err isa ArgumentError
        @test startswith(err.msg, "spin must be")
    end
end

end # module
