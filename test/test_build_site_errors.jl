using Test
using Bifrost
using MonteCarloMeasurements: Particles

# A failure while building one authored segment names the segment: a
# `BuildSiteError` carrying the segment's index, the authored segment, the build stage
# and the original exception, raised at the stages that depend on authored values. This
# file covers field meta, placement, and strain. Errors about the spec as a whole keep
# their own type. All T-GUARDRAIL. The per-particle form (`ParticleSolveError` carrying a
# `BuildSiteError`) is in test_mcm_correctness.jl, "per-particle failures carry the
# particle index". A placement that fails in the unstrained fiber, the fourth stage, is
# in test_connector_strain.jl, "connectors: the unstrained fiber must build too".

_bse_error(f) = try
    f(); nothing
catch e
    e
end

# A straight, then a bend whose `MetaAdd(:radius, -1.0)` makes its radius negative.
function _bse_bad_radius_builder(meta_extra = AbstractMeta[])
    pb = PathBuilder()
    straight!(pb; length = 0.2)
    bend!(pb; radius = 0.05, angle = π / 2, meta = [meta_extra; MetaAdd(:radius, -1.0)])
    return pb
end

@testset "field meta — names segment, stage and cause (T-GUARDRAIL)" begin
    pb = _bse_bad_radius_builder()
    err = _bse_error(() -> build(pb))
    @test err isa BuildSiteError
    @test err.index == 2
    @test err.stage === :field_meta
    @test err.segment isa BendSegment
    @test err.segment === pb.segments[2]               # the authored segment
    # The original cause is one hop away, not wrapped twice.
    @test err.cause isa SegmentDomainError
    @test (err.cause.segment, err.cause.field, err.cause.value) ==
          (:BendSegment, :radius, 0.05 - 1.0)
end

@testset "placement — a coincident jumpto! target names the connector (T-GUARDRAIL)" begin
    pb = PathBuilder()
    straight!(pb; length = 0.25)
    straight!(pb; length = 0.25)
    jumpto!(pb; point = (0.0, 0.0, 0.5))               # the current position
    err = _bse_error(() -> build(pb))
    @test err isa BuildSiteError
    @test err.index == 3
    @test err.stage === :placement
    @test err.segment isa JumpTo
    @test err.cause isa ConnectorInfeasibleError
    @test err.cause.kind === :target_coincides_with_start
end

@testset "strain — a :T_K driving a bend's length factor negative (T-GUARDRAIL)" begin
    # τ = 1 + α_lin·ΔT = −1 must fail before the bend radius is scaled.
    xs = SMF28()
    α = cte(xs.cladding_material, 297.15)
    pb = PathBuilder()
    straight!(pb; length = 0.2)
    bend!(pb; radius = 0.1, angle = 1.0, meta = [MetaAdd(:T_K, -2 / α)])
    err = _bse_error(() -> Fiber(pb; cross_section = xs, T_ref_K = 297.15))
    @test err isa BuildSiteError
    @test err.index == 2
    @test err.stage === :strain
    @test err.segment === pb.segments[2]
    @test err.cause isa AssertionError
    @test occursin("strain factor must be finite and positive", err.cause.msg)
end

@testset "nonpositive strain is rejected before placement (T-GUARDRAIL)" begin
    xs = SMF28()
    α = cte(xs.cladding_material, 297.15)
    zero_delta = prevfloat(-1 / α)
    @test 1 + α * zero_delta == 0.0  # exact zero after Float64 rounding
    for delta in (zero_delta, -2 / α), kind in (:straight, :bend)
        pb = PathBuilder()
        straight!(pb; length = 0.2)
        meta = [MetaAdd(:T_K, delta)]
        if kind === :straight
            straight!(pb; length = 0.1, meta)
        else
            bend!(pb; radius = 0.1, angle = 1.0, meta)
        end
        err = _bse_error(() -> Fiber(pb; cross_section = xs, T_ref_K = 297.15))
        @test err isa BuildSiteError
        @test err.index == 2
        @test err.stage === :strain
        @test err.segment === pb.segments[2]
        @test err.cause isa AssertionError
        @test occursin("strain factor must be finite and positive", err.cause.msg)
    end

    # A strained connector would fail placement if resolved first; a later bad
    # strain must be found before the connector's nominal geometry is built.
    pb = PathBuilder()
    straight!(pb; length = 0.2)
    jumpto!(pb; point = (0.0, 0.0, 0.2), meta = [MetaAdd(:T_K, 1.0)])
    straight!(pb; length = 0.1, meta = [MetaAdd(:T_K, -2 / α)])
    err = _bse_error(() -> Fiber(pb; cross_section = xs, T_ref_K = 297.15))
    @test err isa BuildSiteError
    @test err.index == 3 && err.stage === :strain
end

@testset "message — the segment label, with or without a Nickname (T-GUARDRAIL)" begin
    named = _bse_error(() -> build(_bse_bad_radius_builder([Nickname("paddle-1")])))
    @test sprint(showerror, named) ==
          "BuildSiteError: while building segment 2 (BendSegment \"paddle-1\"), " *
          "applying field meta: SegmentDomainError: BendSegment \"paddle-1\" has " *
          "radius = -0.95; it must be positive."
    plain = _bse_error(() -> build(_bse_bad_radius_builder()))
    @test occursin("segment 2 (BendSegment), applying field meta",
                   sprint(showerror, plain))
    @test segment_label(StraightSegment(0.1), 3) == "segment 3 (StraightSegment)"
    @test segment_label(StraightSegment(0.1; meta = [Nickname("lead-in")]), 1) ==
          "segment 1 (StraightSegment \"lead-in\")"
end

@testset "stage — enumerated, fails closed; the inner stage wins (T-GUARDRAIL)" begin
    seg = StraightSegment(0.1)
    @test_throws ArgumentError BuildSiteError(1, seg, :elsewhere, ErrorException("x"))
    # A BuildSiteError raised inside another stage passes through unchanged, so the
    # original cause stays one hop away.
    stage = Bifrost.PathGeometry._build_stage
    err = _bse_error(() -> stage(() -> stage(() -> error("inner"), 2, seg, :placement),
                                 5, BendSegment(0.1, 1.0), :strain))
    @test err isa BuildSiteError
    @test err.index == 2 && err.stage === :placement && err.segment === seg
    @test err.cause isa ErrorException
end

@testset "spec-level errors keep their own type (T-GUARDRAIL)" begin
    # Raised about the spec as a whole, outside the per-segment stages.
    no_segment = _bse_error(() -> build(PathBuilder()))
    @test no_segment isa ArgumentError
    uncertain = PathBuilder()
    straight!(uncertain; length = 0.2, meta = [MetaAdd(:length, Particles([0.0, 0.01]))])
    @test _bse_error(() -> build(uncertain)) isa ArgumentError
    @test _bse_error(() -> Fiber(uncertain; cross_section = SMF28())) isa ArgumentError
    two = PathBuilder()
    straight!(two; length = 0.2)
    straight!(two; length = 0.3)
    @test _bse_error(() -> build(two; material_factors = [1.0])) isa ArgumentError
    # Connector meta is validated for the whole path before any segment is strained.
    bad_meta = PathBuilder()
    straight!(bad_meta; length = 0.2)
    jumpto!(bad_meta; point = (0.1, 0.0, 0.5), meta = [MetaAdd(:radius, 1.0)])
    @test _bse_error(() -> Fiber(bad_meta; cross_section = SMF28())) isa ArgumentError
end
