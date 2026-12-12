using Test
using LinearAlgebra
using Bifrost
using Bifrost: TEST_GUARD_ROUNDING
using MonteCarloMeasurements

# Geometry-layer perturbation: build(spec) always applies field-level MetaAdd/MetaMul
# to a segment's own fields, leaves foreign meta (e.g. a thermal annotation it cannot
# interpret) inert, and never errors on it. There is no unperturbed build — nominal
# geometry is the build of the mean realization, not a build with meta switched off
# (asserted at the end of this file).

# A PathBuilder from a do-block that authors its segments.
function _spec(f::Function; spin_rate = nothing)
    sb = PathBuilder()
    spin_rate === nothing || spin!(sb; rate = spin_rate)
    f(sb)
    return sb
end

# Build the spec. There is no perturbation keyword, so every test here
# exercises the one build path every realization takes.
_built(f::Function; spin_rate = nothing) =
    build(_spec(f; spin_rate = spin_rate))

# -----------------------------------------------------------------------
# Field-level MCM on a segment's own fields
# -----------------------------------------------------------------------

@testset "perturb — direct field :length on StraightSegment" begin
    seg = _built() do sb
        straight!(sb; length = 1.0, meta = [MetaAdd(:length, 0.05)])
    end.seg[1].segment
    @test seg.length ≈ 1.05 atol = TEST_GUARD_ROUNDING
end

@testset "perturb — direct field :radius on BendSegment" begin
    seg = _built() do sb
        bend!(sb; radius = 0.05, angle = π / 2, meta = [MetaAdd(:radius, 0.01)])
    end.seg[1].segment
    @test seg.radius ≈ 0.06 atol = TEST_GUARD_ROUNDING
    @test seg.angle ≈ π / 2
end

@testset "perturb — direct field :angle on BendSegment" begin
    seg = _built() do sb
        bend!(sb; radius = 0.05, angle = π / 2, meta = [MetaAdd(:angle, π / 12)])
    end.seg[1].segment
    @test seg.angle ≈ π / 2 + π / 12 atol = TEST_GUARD_ROUNDING
    @test seg.radius ≈ 0.05
end

@testset "perturb — direct field :pitch on HelixSegment (MetaMul)" begin
    seg = _built() do sb
        helix!(sb; radius = 0.03, pitch = 0.01, turns = 2.0, meta = [MetaMul(:pitch, 1.1)])
    end.seg[1].segment
    @test seg.pitch ≈ 0.01 * 1.1 atol = TEST_GUARD_ROUNDING
    @test seg.radius ≈ 0.03
end

@testset "perturb — direct field :a on CatenarySegment" begin
    seg = _built() do sb
        catenary!(sb; a = 0.2, length = 1.0, meta = [MetaAdd(:a, 0.002)])
    end.seg[1].segment
    @test seg.a ≈ 0.202 atol = TEST_GUARD_ROUNDING
    @test seg.length ≈ 1.0
end

@testset "perturb — non-matching MCM symbols are ignored" begin
    seg = _built() do sb
        straight!(sb; length = 1.0,
                  meta = [MetaAdd(:not_a_field, 1e6), Nickname("labelled")])
    end.seg[1].segment
    @test arc_length(seg) ≈ 1.0
end

# -----------------------------------------------------------------------
# Geometry is agnostic of foreign meta (e.g. thermal :T_K)
# -----------------------------------------------------------------------

@testset "perturb — foreign :T_K meta is carried inertly (no error, no change)" begin
    # T-GUARDRAIL: :T_K is not a geometry concern. build must not error on it and
    # must not change geometry (no α_lin exists here). Only the fiber layer
    # interprets :T_K.
    seg = _built() do sb
        straight!(sb; length = 2.0, meta = [MetaAdd(:T_K, 100.0)])
    end.seg[1].segment
    @test seg.length == 2.0
    @test arc_length(seg) ≈ 2.0
end

# -----------------------------------------------------------------------
# Geometry construction is scalar-only: ensemble meta payloads are rejected
# -----------------------------------------------------------------------

@testset "perturb — build rejects Particles-valued field meta" begin
    # T-GUARDRAIL: the geometry layer is scalar-only. An ensemble (`Particles`)
    # payload must be resolved before build — via solve(model; uncertainty), which
    # scalarizes per sample, or scalarize(model, i) — so build
    # errors loudly instead of lifting placement to Particles.
    err = try
        _built() do sb
            straight!(sb; length = 1.0, meta = [MetaAdd(:length, 0.0 ± 0.01)])
        end
        nothing
    catch e
        e
    end
    @test err isa ArgumentError
    @test occursin("scalar-only", err.msg)
    @test occursin("distribution", err.msg) || occursin("Particles", err.msg)
end

@testset "perturb — build rejects Particles-valued segment fields" begin
    # T-GUARDRAIL: same scalar-only boundary for directly authored fields.
    err = try
        _built() do sb
            bend!(sb; radius = 0.05 ± 0.001, angle = π / 2)
        end
        nothing
    catch e
        e
    end
    @test err isa ArgumentError
    @test occursin("scalar-only", err.msg)
end

# -----------------------------------------------------------------------
# Field MCM is always applied — there is no unperturbed build
# -----------------------------------------------------------------------

@testset "perturb — build always applies field MCM" begin
    # T-GUARDRAIL: build perturbs unconditionally, so authored meta is
    # never silently dropped and every realization is built the same way. There is
    # no keyword that switches perturbation off.
    spec = _spec() do sb
        straight!(sb; length = 1.0, meta = [MetaAdd(:length, 0.05)])
    end
    @test build(spec).seg[1].segment.length ≈ 1.05 atol = TEST_GUARD_ROUNDING
    @test_throws MethodError build(spec; _perturb = false)
end

@testset "exaggerated geometry scaling preserves segment shape (T-PHYSICS)" begin
    scale = Bifrost.PathGeometry._scale_length_fields
    segments = (StraightSegment(1.0, 3.0), BendSegment(0.1, π / 3, 0.0, 3.0),
                CatenarySegment(0.2, 1.0, 0.0, 3.0),
                HelixSegment(0.03, 0.01, 2.0, 0.0, 3.0))
    for factor in (0.5, 0.9, 0.95, 0.96, 0.98, 1.01, 1.05, 1.06, 1.07, 1.08, 1.1)
        for seg in segments
            scaled = scale(seg, factor, segment_meta(seg))
            @test arc_length(scaled) ≈ factor * arc_length(seg) rtol = TEST_GUARD_ROUNDING
            @test scaled.twist ≈ seg.twist / factor rtol = TEST_GUARD_ROUNDING
            if seg isa BendSegment
                @test scaled.radius ≈ factor * seg.radius rtol = TEST_GUARD_ROUNDING
                @test scaled.angle == seg.angle
            elseif seg isa CatenarySegment
                @test scaled.a ≈ factor * seg.a rtol = TEST_GUARD_ROUNDING
                @test scaled.length ≈ factor * seg.length rtol = TEST_GUARD_ROUNDING
            elseif seg isa HelixSegment
                @test scaled.radius ≈ factor * seg.radius rtol = TEST_GUARD_ROUNDING
                @test scaled.pitch ≈ factor * seg.pitch rtol = TEST_GUARD_ROUNDING
                @test scaled.turns == seg.turns
            end
        end
    end
end

@testset "exaggerated geometry strain conserves spin per segment (T-PHYSICS)" begin
    factors = (1.06, 1.0, 1.0, 0.95)
    lengths = (0.7, 0.5, 0.4, 0.6)
    rate = 30.0
    pb = PathBuilder()
    spin!(pb; rate)
    for length_m in lengths
        straight!(pb; length = length_m)
    end
    scaled = AbstractPathSegment[Bifrost.PathGeometry._scale_length_fields(
        pb.segments[i], factors[i], segment_meta(pb.segments[i])) for i in eachindex(lengths)]
    spec = PathBuilder(pb.start_point, pb.start_outgoing_tangent, scaled,
                       copy(pb.spin_run), copy(pb.spin_rates))
    path = build(spec; material_factors = collect(factors))
    boundaries = cumsum([0.0; collect(factors .* lengths)])
    for i in eachindex(lengths)
        midpoint = boundaries[i] + factors[i] * lengths[i] / 2
        @test spin_rate(path, midpoint) ≈ rate / factors[i] rtol = TEST_GUARD_ROUNDING
        @test spin_phase(path, midpoint) ≈
            rate * (sum(lengths[1:i-1]; init = 0.0) + lengths[i] / 2) rtol =
                  TEST_GUARD_ROUNDING
        @test total_spin(path; s_start = boundaries[i], s_end = boundaries[i+1]) ≈
            rate * lengths[i] rtol = TEST_GUARD_ROUNDING
    end
end
