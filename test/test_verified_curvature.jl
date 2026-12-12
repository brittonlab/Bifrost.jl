using Test
using Bifrost
using Bifrost: TEST_GUARD_ROUNDING

@testset "segment curvature scales and features (T-PHYSICS)" begin
    @test isinf(scale_m(StraightSegment(1.0)))
    @test scale_m(BendSegment(0.25, 1.0)) == 0.25
    cat = CatenarySegment(0.1, 1.0)
    @test scale_m(cat) == 0.1
    @test isempty(breakpoints_interior(cat))
    @test breakpoints_resolution(cat) ≈
          [0.1, 0.3, 0.4, 0.5, 0.6, 0.7, 0.9] atol = TEST_GUARD_ROUNDING
    helix = HelixSegment(0.2, 0.1, 1.0)
    @test scale_m(helix) ≈ (0.2^2 + (0.1 / 2π)^2) / 0.2 rtol = TEST_GUARD_ROUNDING
    @test isempty(breakpoints_interior(helix))
    @test isempty(breakpoints_resolution(helix))
end
