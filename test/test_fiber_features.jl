using Test, Bifrost
include(joinpath(@__DIR__, "physical_fixture.jl"))

@testset "realized feature reuse (T-GUARDRAIL)" begin
    # Cached geometry must retain every exact feature and remain owned by its snapshot.
    # Recomputing through the uncached geometry route detects stale or missing rows.
    PG, FP = Bifrost.PathGeometry, Bifrost.FiberPath
    for sinusoid in (false, true), n in (1, 4)
        draw, value = physical_draw(n)
        fiber = solve(physical_model(value; sinusoid); uncertainty = draw)
        samples = getfield(fiber, :_samples)
        nominal = getfield(fiber, :_nominal)
        points = PG._physical_feature_breakpoints(nominal.path)
        for sample in [nominal; samples]
            @test sample._features == [PG._segment_feature_positions(sample.path, c)
                                       for c in eachindex(sample.path.seg)]
            expected = PG._physical_feature_breakpoints(sample.path)
            @test fiber_breakpoints(sample) == expected
            exposed = fiber_breakpoints(sample)
            empty!(exposed)
            @test fiber_breakpoints(sample) == expected
        end
        for sample in samples, c in eachindex(sample.path.seg)
            sample.path.L0[c] > 0 || continue
            for s in PG._segment_feature_positions(sample.path, c)
                push!(points, nominal.path.u0[c] + s * (nominal.path.L0[c] /
                                                         sample.path.L0[c]))
            end
        end
        @test FP._ensemble_feature_breakpoints(samples, nominal) == sort!(unique!(points))
        snapshot = deepcopy(fiber)
        @test snapshot._features == fiber._features
        @test snapshot._features !== fiber._features
        for (a, b) in zip(getfield(snapshot, :_samples), samples)
            @test a._features == b._features
            @test a._features !== b._features
        end
    end
    path = PathModel()
    catenary!(path; a = 1.0, length = 5.0)
    labframe!(path)
    fiber = solve(FiberModel(path; cross_section = SMF28(), T_ref_K = 250.0))
    @test isempty(fiber._features[1])
    @test issubset([0.5, 1.5, 2.5, 3.5, 4.5], fiber_breakpoints(fiber))
    @test fiber_breakpoints(fiber) == PG._physical_feature_breakpoints(fiber.path)
end

@testset "a lane identical to the nominal adds no breakpoint (T-GUARDRAIL)" begin
    # A one-lane ensemble's lane realizes the nominal exactly, so the merge returns the
    # nominal's own breakpoints. Catches a lane feature mapped an ulp away from its
    # nominal twin, which leaves a sliver interval far below the step floor.
    PG, FP = Bifrost.PathGeometry, Bifrost.FiberPath
    draw, value = physical_draw(1)
    fiber = solve(physical_model(value; sinusoid = true); uncertainty = draw)
    samples, nominal = getfield(fiber, :_samples), getfield(fiber, :_nominal)
    @test only(samples).path.L0 == nominal.path.L0
    @test FP._ensemble_feature_breakpoints(samples, nominal) ==
          PG._physical_feature_breakpoints(nominal.path, nominal._features)
end

@testset "every segment type declares both kinds of feature (T-GUARDRAIL)" begin
    # Neither function has a fallback, so a segment type that forgets one fails at the
    # first breakpoint query instead of silently declaring nothing. Catches a fallback
    # method added for AbstractPathSegment, and a new segment type missing either method.
    PG = Bifrost.PathGeometry
    types = [T for T in (getfield(PG, n) for n in names(PG; all = true))
             if T isa Type && T <: PG.AbstractPathSegment &&
                !isabstracttype(Base.unwrap_unionall(T))]
    @test length(types) >= 9
    for f in (breakpoints_interior, breakpoints_resolution)
        @test !hasmethod(f, Tuple{PG.AbstractPathSegment})
        for T in types
            @test hasmethod(f, Tuple{T})
        end
    end
end
