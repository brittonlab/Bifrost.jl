using Test
using Bifrost
using MonteCarloMeasurements: Particles

# T-GUARDRAIL: `Base.show` methods must render every high-value
# user-facing struct without erroring, keep the full (top-level) display distinct
# from the compact (nested) display, stay bounded in length regardless of how large
# the underlying geometry is, and remain safe on MCM `Particles`-carrying fields.
# Structural checks only; no tuned numerical thresholds.

@testset "Base.show methods" begin

    # -------------------------------------------------------------------
    # Fixtures
    # -------------------------------------------------------------------
    xs = SMF28()

    sb = PathBuilder()
    straight!(sb; length = 5.0, meta = [Nickname("lead-in")])
    bend!(sb; radius = 4.458, angle = π / 2, meta = [Nickname("90° bend")])
    straight!(sb; length = 8.0, meta = [Nickname("lead-out")])
    built = build(sb)
    fiber = Fiber(built; cross_section = xs, T_ref_K = 297.15)
    samples = sample_path(built, 0.0, path_length(built))
    sb_conn = PathBuilder()
    jumpto!(sb_conn; point = (0.5, 0.0, 1.2))
    connector = build(sb_conn).seg[1].segment

    sb_open = PathBuilder()
    straight!(sb_open; length = 1.0)

    two_tier_structs = Any[fiber, xs, sb, sb_open, built, samples, connector]

    leaf_segments = Any[
        StraightSegment(5.0),
        BendSegment(4.458, π / 2),
        CatenarySegment(0.03, 0.10),
        HelixSegment(0.05, 0.01, 3.0),
        JumpTo((0.5, 0.0, 1.2); meta = [Nickname("c")]),
        samples.samples[1],
    ]

    # -------------------------------------------------------------------
    # 1. No error, non-empty output for every struct in scope.
    # -------------------------------------------------------------------
    @testset "renders without error" begin
        for x in two_tier_structs
            @test !isempty(sprint(show, x))
            @test !isempty(sprint(show, MIME("text/plain"), x))
        end
        for seg in leaf_segments
            @test !isempty(sprint(show, seg))
        end
    end

    # -------------------------------------------------------------------
    # 2. Full display names the type and key fields.
    # -------------------------------------------------------------------
    @testset "full display contains type name and key fields" begin
        fiber_full = sprint(show, MIME("text/plain"), fiber)
        @test occursin("Fiber", fiber_full)
        for label in ("cross_section", "path", "T_ref_K", "domain")
            @test occursin(label, fiber_full)
        end

        xs_full = sprint(show, MIME("text/plain"), xs)
        @test occursin("StepIndexCrossSection", xs_full)
        for label in ("core_material", "cladding_material", "core_diameter_m",
                      "ellipticity")
            @test occursin(label, xs_full)
        end

        built_full = sprint(show, MIME("text/plain"), built)
        for label in ("segments", "spin_runs", "arc_length_m")
            @test occursin(label, built_full)
        end
    end

    # -------------------------------------------------------------------
    # 3. Compact strictly summarizes: shorter than full, omits full's rows —
    #    "full at the top level, compact when nested" contract.
    # -------------------------------------------------------------------
    @testset "compact vs full contract" begin
        for x in two_tier_structs
            compact_str = sprint(show, x)
            full_str = sprint(show, MIME("text/plain"), x)
            @test length(compact_str) < length(full_str)
        end
        @test !occursin("cross_section =", sprint(show, fiber))
        @test occursin("cross_section =", sprint(show, MIME("text/plain"), fiber))
    end

    # -------------------------------------------------------------------
    # 4. Nesting stays summarized regardless of underlying size.
    # -------------------------------------------------------------------
    @testset "large fixture stays bounded" begin
        sb_big = PathBuilder()
        for _ in 1:200
            straight!(sb_big; length = 0.1)
        end
        built_big = build(sb_big)

        full_big = sprint(show, MIME("text/plain"), built_big)
        @test length(full_big) < 2000
        @test occursin("more)", full_big)
        @test !occursin("Straight(L=0.1 m), Straight(L=0.1 m), Straight(L=0.1 m), " *
                        "Straight(L=0.1 m), Straight(L=0.1 m), Straight(L=0.1 m), " *
                        "Straight(L=0.1 m), Straight(L=0.1 m), Straight(L=0.1 m)",
                        full_big)

        compact_big = sprint(show, built_big)
        @test occursin("200 segments", compact_big)
    end

    # -------------------------------------------------------------------
    # 5. Nested fields are described, never dumped.
    # -------------------------------------------------------------------
    @testset "nested fields summarized" begin
        # The connector's inner path appears as its compact list of pieces.
        connector_full = sprint(show, MIME("text/plain"), connector)
        @test occursin("pieces = Bend(R=0.25 m", connector_full)
        @test occursin("min_bend_radius_m = 0.25", connector_full)
        @test length(connector_full) < 500
    end

    # -------------------------------------------------------------------
    # 6. Nested-in-container values use the compact form.
    # -------------------------------------------------------------------
    @testset "array display uses compact form" begin
        arr_str = sprint(show, [fiber, fiber])
        @test length(arr_str) < 500
        @test !occursin("cross_section =", arr_str)
    end

    # -------------------------------------------------------------------
    # 7. MCM `Particles` compatibility: show must not branch/coerce/error on an
    #    uncertain scalar.
    # -------------------------------------------------------------------
    @testset "MCM Particles compatibility" begin
        sb_mcm = PathBuilder()
        straight!(sb_mcm; length = 5.0,
                  meta = [MetaAdd(:length, Particles(50))])

        # Geometry construction (build/Fiber) is scalar-only; uncertainty lives
        # on the authoring-layer PathBuilder pre-build, and on FiberModel, which
        # wraps an uncertain spec for realization. Both must show without
        # branching/coercing/erroring on the Particles value.
        full_mcm = sprint(show, MIME("text/plain"), sb_mcm)
        @test !isempty(full_mcm)
        @test length(full_mcm) < 2000
        @test !isempty(sprint(show, sb_mcm))

        model_mcm = FiberModel(sb_mcm; cross_section = xs, T_ref_K = 297.15)
        model_full_mcm = sprint(show, MIME("text/plain"), model_mcm)
        @test !isempty(model_full_mcm)
        @test length(model_full_mcm) < 2000
        @test !isempty(sprint(show, model_mcm))
    end

    # -------------------------------------------------------------------
    # 8. Segment meta reporting: the nickname (if any) is always a bare string —
    #    never wrapped as "Nickname(...)" — and non-Nickname meta is reported too.
    # -------------------------------------------------------------------
    @testset "segment meta reporting" begin
        plain_seg = StraightSegment(1.0)
        @test !occursin("Nickname", sprint(show, plain_seg))

        named_seg = StraightSegment(1.0; meta = [Nickname("lead-in")])
        named_str = sprint(show, named_seg)
        @test occursin("\"lead-in\"", named_str)
        @test !occursin("Nickname", named_str)

        # A segment with meta beyond Nickname reports it (standalone: inline).
        annotated_seg = BendSegment(4.458, π / 2, 0.0; meta = [MetaAdd(:T_K, 2.0)])
        annotated_str = sprint(show, annotated_seg)
        @test occursin("MetaAdd", annotated_str)
        @test occursin("T_K", annotated_str)
    end

    # -------------------------------------------------------------------
    # 9. Meta dedup lookup table: segments sharing the same non-Nickname meta
    #    pattern collapse to one symbolic key in a container's full display.
    # -------------------------------------------------------------------
    @testset "meta dedup lookup table" begin
        sb_meta = PathBuilder()
        straight!(sb_meta; length = 5.0,
                  meta = [Nickname("a"), MetaAdd(:T_K, 2.0)])
        bend!(sb_meta; radius = 4.458, angle = π / 2,
              meta = [Nickname("b"), MetaAdd(:T_K, 2.0)])
        straight!(sb_meta; length = 8.0, meta = [MetaMul(:length, 0.9)])

        full_str = sprint(show, MIME("text/plain"), sb_meta)
        @test occursin("meta key:", full_str)
        @test occursin("meta1", full_str)
        @test occursin("meta2", full_str)
        # The shared MetaAdd(:T_K, 2.0) pattern is rendered exactly once (in the
        # lookup table), not once per segment that carries it.
        @test count("MetaAdd", full_str) == 1
        @test occursin("[meta1]", full_str)

        # Outside a container's full display (no registry in scope), the same
        # segment falls back to inlining its meta directly.
        standalone_str = sprint(show, sb_meta.segments[1])
        @test occursin("MetaAdd", standalone_str)
        @test !occursin("meta key:", standalone_str)
    end

    # -------------------------------------------------------------------
    # 10. The 10 pre-existing custom-show structs now follow the same
    #     compact/full convention established here.
    # -------------------------------------------------------------------
    @testset "pre-existing structs follow the established convention" begin
        model = FiberModel(sb; cross_section = xs, T_ref_K = 297.15)
        model_compact = sprint(show, model)
        model_full = sprint(show, MIME("text/plain"), model)
        @test length(model_compact) < length(model_full)
        for label in ("path", "cross_section", "T_ref_K", "particle_count")
            @test occursin(label, model_full)
        end

        report = cross_section_report(xs)
        report_compact = sprint(show, report)
        report_full = sprint(show, MIME("text/plain"), report)
        @test startswith(report_compact, "CrossSectionReport(")
        @test length(report_compact) < length(report_full)
        for label in ("n_phase_eff", "n_group_eff", "n_phase_total", "n_group_total",
                      "normalized_frequency", "numerical_aperture",
                      "dispersion_parameter", "beat_length_core_noncircularity_m")
            @test occursin(label, report_full)
        end

        # Keep this open-path fixture: scalar phase/DGD need no lab connector.
        problems = PropagationProblem.(Ref(fiber), [1500e-9, 1550e-9];
                                       quantities = (:dgd, :phase))
        for result in solve.(problems)
            results_compact = sprint(show, result)
            results_full = sprint(show, MIME("text/plain"), result)
            @test length(results_compact) < length(results_full)
            for label in ("J", "J_dw", "dgd", "phase")
                @test occursin(label, results_full)
            end
        end

        # Polarization types: qualified `Base.show`, not a bare `show` overload.
        input_state = Canonical.H()
        @test startswith(sprint(show, input_state), "JonesVector")
        dps = DeltaPhiState(0.5, 1.0)
        @test sprint(show, dps) == "DeltaPhiState(θ=0.5, ϕ=1.0)"
    end
end
