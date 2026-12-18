using Test
using Bifrost
using Bifrost: python_name, python_names, python_guest_names, python_keywords,
               to_python
using MonteCarloMeasurements: Particles

@testset "python_name spells names in ASCII (T-GUARDRAIL)" begin
    @test python_name(:path_length) === :path_length
    @test python_name(:straight!) === :straight_b
    @test python_name(:λ_m) === :lambda_m
    @test python_name(:generator_Kω) === :generator_Kw
    @test python_name(:n_core_dω) === :n_core_dw
    @test python_name(:β_shift_common_mode) === :beta_shift_common_mode
    @test_throws ArgumentError python_name(:ℓ)
end

# Every exported name reaches Python under exactly one spelling. Fires when a new export
# shares a Python spelling with an existing one (`n_core_dω` beside a new `n_core_dw`) or
# carries a non-Greek Unicode character.
@testset "every export has a distinct Python spelling (T-GUARDRAIL)" begin
    for mod in (Bifrost, Bifrost.Plots, Bifrost.Utils.Distributions,
                Bifrost.Utils.TruncatedDistributions)
        spellings = python_names(mod)
        @test length(spellings) == length(names(mod))
        @test all(isascii, keys(spellings))
    end
    collide(x) = x
    collide(; n_dω = 1, n_dw = 2) = n_dω + n_dw
    @test_throws ArgumentError python_keywords(collide)
end

# Each Python namespace forwards several modules: `bf` forwards Bifrost and Bifrost.Plots,
# and `bf.dist` Distributions and TruncatedDistributions, which share names such as
# `mean`. Fires when two forwarded modules export different objects under one spelling.
@testset "modules forwarded together agree on shared names (T-GUARDRAIL)" begin
    for mods in ((Bifrost, Bifrost.Plots),
                 (Bifrost.Utils.Distributions, Bifrost.Utils.TruncatedDistributions))
        guest = python_guest_names(mods...)
        @test length(guest) == length(union((keys(python_names(m)) for m in mods)...))
    end
    D = Bifrost.Utils.Distributions
    TD = Bifrost.Utils.TruncatedDistributions
    @test python_guest_names(D, TD)["mean"] == (D, "mean")
    @test python_guest_names(D, TD)["BasicBoxTruncatedMvNormal"][1] === TD
    first_module = Module(:First)
    second_module = Module(:Second)
    Core.eval(first_module, :(export f; f() = 1))
    Core.eval(second_module, :(export f; f() = 2))
    @test_throws ArgumentError python_guest_names(first_module, second_module)
end

@testset "python_keywords maps ASCII keywords to Julia's (T-GUARDRAIL)" begin
    probe(; λ_m = 1.0, length = 2.0) = λ_m + length
    kws = python_keywords(probe)
    @test kws == Dict("lambda_m" => "λ_m", "length" => "length")
end

# A polarization representation reaches Python as a Julia object, so it keeps its type
# and can be handed back; any other numeric array becomes a numpy array. Fires when a new
# representation type is left out of the rule.
@testset "Python keeps polarization values as Julia objects (T-GUARDRAIL)" begin
    PM = Bifrost.PolarizationMath
    C = PM.Canonical
    for x in (C.H(), PM.stokes(C.H()), C.hwp(0.3), PM.mueller(C.hwp(0.3)),
              PM.coherency(C.H()))
        @test Bifrost._python_array_form(to_python(x)) === :julia
    end
    @test Bifrost._python_array_form(to_python(ComplexF64[1 0; 0 1])) === :numpy
    @test Bifrost._python_array_form(to_python(Any[C.H(), "a"])) === :list
end

# Ensemble arrays reach Python with the sample axis last. The alignment check fires if
# the samples of one entry are reversed or interleaved with another entry's.
@testset "to_python puts the sample axis last (T-GUARDRAIL)" begin
    a = Particles([1.0, 2.0, 3.0])
    b = Particles([10.0, 20.0, 30.0])
    @test to_python(a) === a
    @test to_python(complex(a, b)) == [1.0 + 10.0im, 2.0 + 20.0im, 3.0 + 30.0im]
    S = to_python([a b; b a])
    @test size(S) == (2, 2, 3)
    @test S[1, 2, :] == [10.0, 20.0, 30.0] && S[2, 1, :] == [10.0, 20.0, 30.0]
    @test S[1, 1, :] == [1.0, 2.0, 3.0]
    @test to_python([1.0, 2.0]) == [1.0, 2.0]
end

@testset "to_python turns result records into NamedTuples (T-GUARDRAIL)" begin
    group = ParticleGroup()
    newparticle!(group, "length_m", Utils.Uniform(0.9, 1.1))
    draw, length_m = solve(group; nsamples = 3)
    length_m.particles .= [0.973, 1.091, 0.926]
    path = PathModel()
    straight!(path; length = length_m)
    labframe!(path)
    fiber = solve(FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15);
                  uncertainty = draw)
    solution = solve(PropagationProblem(fiber, 1550e-9; quantities = (:J,)))
    r = to_python(solution)
    @test r isa NamedTuple
    @test keys(r) == map(python_name, fieldnames(typeof(solution)))
    @test size(r.J) == (2, 2, 3)
    @test r.J[:, :, 2] == map(z -> complex(real(z).particles[2], imag(z).particles[2]),
                              solution.J)
    @test r.dgd isa NotComputedError
    @test r.fiber === solution.fiber && r.uncertainty === draw
    @test r.stats[1] isa NamedTuple && r.stats[1].intervals[1] isa NamedTuple
    @test r.stats[1].intervals[1].accepted_steps ==
          solution.stats[1].intervals[1].accepted_steps
    @test to_python((draw, length_m)) === (draw, length_m)
end

@testset "to_python turns sampled paths, reports and spectra into NamedTuples (T-GUARDRAIL)" begin
    path = PathModel()
    straight!(path; length = 1.0)
    bend!(path; radius = 0.05, angle = 1.0)
    fiber = solve(FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15))
    centerline = to_python(sample_path(fiber.path, 0.0, s_end(fiber.path); fidelity = 1.0))
    @test centerline isa NamedTuple && centerline.samples[1] isa NamedTuple
    @test centerline.samples[end].position == sample_path(fiber.path, 0.0,
        s_end(fiber.path); fidelity = 1.0).samples[end].position
    report = to_python(cross_section_report(SMF28()))
    @test report isa NamedTuple && report.lambda_m == 1550e-9
    f = u.c / 1550e-9
    gain = to_python(nl_gain(:raman, SMF28(), f, [12e12, 13e12], :forward))
    @test gain isa NamedTuple && gain.gain isa Vector{Float64} && gain.kind === :raman
    noise = to_python(nl_intensity(:raman, fiber, f, [12e12], :forward, 1.0, 1e9))
    @test noise isa NamedTuple && noise.fiber isa Fiber
end

# Python has no Symbol type, so every exported method taking a Symbol argument also takes
# a string there. Fires when a new method types a positional argument `::Symbol` alone.
# Keyword types are not in a method's signature, so a keyword taking a Symbol is not
# checked here.
@testset "every Symbol argument also takes a string (T-GUARDRAIL)" begin
    # Types Bifrost constructs for its caller, never from a caller's input.
    built_by_bifrost = (BudgetNotMetError, BuildSiteError, ConnectorInfeasibleError,
                        ConnectorJointError, LabPortError, NotComputedError,
                        ParticleGroupSolution, NonlinearGainSpectrum,
                        NonlinearIntensitySpectrum, CutoffWavelengthBound,
                        NonlinearCoherency, NonlinearGainTransfer)
    symbol_only = String[]
    for mod in (Bifrost, Bifrost.Plots, Bifrost.PolarizationMath.Canonical), n in names(mod)
        obj = getfield(mod, n)
        (obj isa Function || obj isa Type) && !(obj in built_by_bifrost) || continue
        for m in methods(obj)
            params = collect(Base.unwrap_unionall(m.sig).parameters)[2:end]
            for i in eachindex(params)
                P = params[i]
                vararg = P isa Core.TypeofVararg
                T = vararg ? P.T : P
                T isa Type && T !== Union{} && T <: Symbol || continue
                args = [params[1:i-1]; String]
                vararg || append!(args, params[i+1:end])
                hasmethod(obj, Base.rewrap_unionall(Tuple{args...}, m.sig)) ||
                    push!(symbol_only, "$n($(join(params, ", "))) argument $i")
            end
        end
    end
    @test symbol_only == String[]
end
