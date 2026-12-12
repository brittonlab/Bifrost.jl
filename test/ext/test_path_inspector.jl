using Test
using Bifrost

import PlotlyBase
include(joinpath(@__DIR__, "..", "human", "test_helper.jl"))

# T-GUARDRAIL: labels belong to the scene overlay, with a backing that masks the
# grid. A text trace would participate in WebGL depth testing when the camera turns.
@testset "Labels above the 3D grid" begin
    builder = PathBuilder()
    straight!(builder; length = 0.1, meta = [Nickname("lead")])
    fiber = Fiber(builder; cross_section = SMF28())
    function check_labels(scene, expected)
        labels = get(scene, :annotations, [])
        @test Set(label[:text] for label in labels) == Set(expected)
        @test all(label -> get(label, :bgcolor, nothing) == scene[:bgcolor], labels)
    end
    path_plot = inspect(fiber.path)
    fiber_plot = inspect(fiber; λ_m = 1550e-9)
    check_labels(path_plot.layout[:scene], ["lead"])
    check_labels(fiber_plot.layout[:scene], ["lead"])
    check_labels(fiber_plot.layout[:scene2], ["S1", "S2", "S3"])
    variants = DemoHelper.dh_variant_row([("reference", fiber.path, [1])])
    check_labels(variants.layout[:scene], ["reference"])
    landmark = (s1 = 0.0, s2 = 0.6, s3 = 0.8, name = "launch")
    sphere = DemoHelper.dh_poincare_sphere([]; markers = [landmark])
    check_labels(sphere.layout[:scene], ["H", "V", "D", "A", "R", "L", "launch"])
end

# T-GUARDRAIL: coincident centerlines expose both styles and zero separation.
# Stretching only the second straight pins the comparison at the segment join.
@testset "Expansion comparison uses corresponding points" begin
    function two_straights(second_length)
        pb = PathBuilder()
        straight!(pb; length = 0.5)
        straight!(pb; length = second_length)
        return build(pb)
    end
    baseline = two_straights(0.5)
    warm, cold, distance = DemoHelper.dh_expansion_compare(baseline, baseline).data
    @test warm[:line][:width] > cold[:line][:width]
    @test cold[:line][:dash] == "dash"
    @test all(iszero, distance[:y])
    distance = DemoHelper.dh_expansion_compare(baseline, two_straights(0.75)).data[3]
    @test all(iszero, distance[:y][distance[:x] .<= 0.5])
    @test last(distance[:y]) == 250_000  # 0.25 m in µm
end
