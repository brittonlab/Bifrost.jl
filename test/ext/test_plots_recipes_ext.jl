using Test
using LinearAlgebra
using Bifrost
using Bifrost: TEST_GUARD_ROUNDING
using Bifrost.PathIntegral: _fixed_budget_run, SolverParams
using MonteCarloMeasurements: Particles, pmean, pquantile, pminimum, pmaximum
using RecipesBase
isdefined(@__MODULE__, :_fixture_lane_run) ||
    include(joinpath(@__DIR__, "..", "fixed_lane_fixture.jl"))
isdefined(@__MODULE__, :_pr_fiber) ||
    include(joinpath(@__DIR__, "..", "plot_recipe_fixture.jl"))

# Recipe structure: exercises PlotsRecipesExt without any plotting backend.


_pr_ext() = Base.get_extension(Bifrost, :PlotsRecipesExt)
_pr_apply(args...; attrs...) =
    RecipesBase.apply_recipe(Dict{Symbol,Any}(attrs), args...)

@testset "numeric polarization states with explicit coordinates" begin
    path = PathModel()
    straight!(path; length = 1.0)
    labframe!(path)
    fiber = solve(FiberModel(path; cross_section = _pr_XS, T_ref_K = 250.0))
    wavelengths = [1540e-9, 1550e-9]
    solutions = solve.(PropagationProblem.(Ref(fiber), wavelengths; quantities = (:J,)))
    states = [stokes(s.J * Canonical.V()) for s in solutions]
    coordinates = 1e9 .* wavelengths
    rd = _pr_apply(coordinates, states, :poincare; coordinate_label = "Wavelength (nm)")
    @test length(rd) == 5
    @test rd[end - 2].plotattributes[:colorbar_title] == "Wavelength (nm)"
    @test rd[end - 2].plotattributes[:line_z] == coordinates
    @test length(_pr_apply(coordinates, states, :ellipse)) == length(states) + 1
    @test_throws ArgumentError _pr_apply([1.0], states, :poincare)
    @test_throws ArgumentError _pr_apply(coordinates, states, :unknown)

    physical = _fixture_realizations(_pr_model_mcm())
    wavelengths_mcm = [1500e-9, 1600e-9]
    runs_mcm = [_fixture_lane_run(physical, λ, true, SolverParams();
                                  physical_path = physical.physical_path)
                for λ in wavelengths_mcm]
    states_mcm = [_pr_state(r.J) for r in runs_mcm]
    sampled = _pr_apply(wavelengths_mcm, states_mcm, :poincare;
                        particles = :swarm, coordinate_label = "Wavelength (m)")
    @test length(sampled) == 6
    @test sampled[end - 2].plotattributes[:colorbar_title] == "Wavelength (m)"
end

# T-GUARDRAIL: the extension activates once RecipesBase is loaded.
@testset "extension loads" begin
    @test _pr_ext() !== nothing
end

@testset "dgd/phase xy recipes" begin
    f = _pr_fiber()
    runs = [_fixed_budget_run(f, λ, true, SolverParams()) for λ in _pr_LAMBDAS]
    states = [_pr_state(run.J) for run in runs]
    coordinates = 1e9 .* _pr_LAMBDAS

    # The plotted DGD values are numerical queries on the matrices; the
    # caller supplies the displayed coordinates and units.
    x = coordinates
    y = 1e12 .* [dgd(r.J, r.J_dw) for r in runs]
    @test length(x) == length(y) == length(_pr_LAMBDAS)
    @test y ≈ 1e12 .* [r.dgd for r in runs]

    phases_deg = (180 / π) .* [common_mode_phase(f; λ_m = λ) for λ in _pr_LAMBDAS]
    rd = _pr_apply(coordinates, phases_deg, :samples;
                   coordinate_label = "Wavelength (nm)",
                   yguide = "Common-mode phase (°)")
    @test length(rd) == 1
    @test rd[1].plotattributes[:yguide] == "Common-mode phase (°)"
end

@testset "numeric state scalar-kind recipes" begin
    f = _pr_fiber()
    runs = [_fixed_budget_run(f, λ, true, SolverParams()) for λ in _pr_LAMBDAS]
    states = [_pr_state(run.J) for run in runs]
    coordinates = 1e9 .* _pr_LAMBDAS

    # Explicit :dop selects degree of polarization.
    rd = _pr_apply(coordinates, states, :dop; coordinate_label = "Wavelength (nm)")
    @test length(rd) == 1

    for kind in (:dop, :azimuth, :ellipticity, :s1, :s2, :s3)
        rd_kind = _pr_apply(coordinates, states, kind)
        @test length(rd_kind) == 1
    end
    @test_throws ArgumentError _pr_apply(coordinates, states, :not_a_kind)
end

# T-GUARDRAIL: the sequential unwrap at period π recovers a continuous
# trajectory from a principal-value sequence that wraps twice.
@testset "_unwrap_azimuth! recovers a continuous trajectory" begin
    ext = _pr_ext()
    # ψ = -0.3·i rad, wrapped to the (-π/2, π/2] principal value at each
    # step (mimicking a steadily rotating azimuth sampled coarsely enough
    # to cross the ±π/2 boundary between samples).
    true_ψ = [-0.3 * i for i in 0:8]
    wrapped = [mod(ψ + π / 2, π) - π / 2 for ψ in true_ψ]
    unwrapped = ext._unwrap_azimuth!(copy(wrapped))
    @test unwrapped ≈ true_ψ
    @test all(abs(unwrapped[i] - unwrapped[i-1]) <= π / 2 + 1e-9
              for i in 2:length(unwrapped))
end

# T-GUARDRAIL: `unwrap = true` only ever applies to `:azimuth`; every other
# kind hard-errors rather than silently ignoring it.
@testset "numeric azimuth unwrap option" begin
    f = _pr_fiber()
    runs = [_fixed_budget_run(f, λ, true, SolverParams()) for λ in _pr_LAMBDAS]
    states = [_pr_state(run.J) for run in runs]
    coordinates = 1e9 .* _pr_LAMBDAS

    rd_wrapped = _pr_apply(coordinates, states, :azimuth)
    rd_unwrapped = _pr_apply(coordinates, states, :azimuth; unwrap = true)
    _, y_wrapped = rd_wrapped[1].args
    _, y_unwrapped = rd_unwrapped[1].args
    @test length(y_unwrapped) == length(y_wrapped)
    # No wrap crossed over this short sweep, so unwrapping is a no-op.
    @test y_unwrapped ≈ y_wrapped

    for kind in (:dop, :s1, :s2, :s3, :ellipticity, :poincare, :ellipse)
        @test_throws ArgumentError _pr_apply(coordinates, states, kind; unwrap = true)
    end
end

@testset "xy recipes with MCM ribbon + particles modifier" begin
    physical = _fixture_realizations(_pr_model_mcm())
    wavelengths_mcm = [1500e-9, 1600e-9]
    runs_mcm = [_fixture_lane_run(physical, λ, true, SolverParams();
                                  physical_path = physical.physical_path)
                for λ in wavelengths_mcm]
    states_mcm = [_pr_state(r.J) for r in runs_mcm]
    coordinates_mcm = 1e9 .* wavelengths_mcm

    x_numeric = coordinates_mcm
    y_numeric = 1e12 .* [r.dgd for r in runs_mcm]
    samples(; kwargs...) = _pr_apply(x_numeric, y_numeric, :samples;
                                     coordinate_label = "Wavelength (nm)", kwargs...)
    expected_mean = pmean.(y_numeric)
    for mode in (:mean, :ribbon595, :minmax, :swarm)
        result = samples(; particles = mode)
        x, y = result[end].args
        @test x == x_numeric
        @test y ≈ expected_mean
        @test result[end].plotattributes[:xguide] == "Wavelength (nm)"
    end

    rd = samples()
    @test length(rd) == 1
    expected_ribbon = (expected_mean .- pquantile.(y_numeric, 0.05),
                       pquantile.(y_numeric, 0.95) .- expected_mean)
    @test all(a ≈ b for (a, b) in zip(rd[1].plotattributes[:ribbon], expected_ribbon))
    x, y = rd[1].args
    @test eltype(x) == Float64
    @test eltype(y) == Float64

    rd = samples(; particles = :mean)
    @test length(rd) == 1
    @test !haskey(rd[1].plotattributes, :ribbon)

    rd = samples(; particles = :minmax)
    expected_ribbon = (expected_mean .- pminimum.(y_numeric),
                       pmaximum.(y_numeric) .- expected_mean)
    @test all(a ≈ b for (a, b) in zip(rd[1].plotattributes[:ribbon], expected_ribbon))

    rd = samples(; particles = :swarm)
    @test length(rd) == 2
    @test rd[1].plotattributes[:seriestype] === :scatter
    @test length(rd[1].args[1]) == sum(length(v.particles) for v in y_numeric)
    @test_throws ArgumentError samples(; particles = :bogus)

end

@testset "poincare recipe" begin
    f = _pr_fiber()
    runs = [_fixed_budget_run(f, λ, true, SolverParams()) for λ in _pr_LAMBDAS]
    states = [_pr_state(run.J) for run in runs]
    coordinates = 1e9 .* _pr_LAMBDAS

    # 3D shell (wireframe surface + principal circles) always renders,
    # followed by the trajectory line and its bold green/red start/end
    # markers.
    rd = _pr_apply(coordinates, states, :poincare;
                   coordinate_label = "Wavelength (nm)")
    @test length(rd) == 5
    @test all(length(series.args) == 3 for series in rd)
    @test length(rd[end].args) == 3  # 3D end marker
    @test rd[end].plotattributes[:markercolor] === :red
    @test rd[end - 1].plotattributes[:markercolor] === :green
    @test rd[end - 2].plotattributes[:seriestype] === :path3d
    @test rd[end - 2].plotattributes[:colorbar_title] == "Wavelength (nm)"

    attrs = Dict{Symbol,Any}(:coordinate_label => "Wavelength (nm)")
    RecipesBase.apply_recipe(attrs, coordinates, states, :poincare)
    @test attrs[:framestyle] == :none
    @test attrs[:grid] == false

    # Equatorial projection: circle + (line + 2 endpoints).
    rd = _pr_apply(coordinates, states, :poincare;
                   coordinate_label = "Wavelength (nm)", projection = :equatorial)
    @test length(rd) == 4
    @test all(length(series.args) == 2 for series in rd)
    @test rd[end - 2].plotattributes[:seriestype] === :path
    @test length(rd[end].args) == 2  # 2D end marker

    # MCM: every particles mode but :mean adds one cloud series ahead of
    # the line + endpoints; :mean renders the nominal trajectory alone.
    physical = _fixture_realizations(_pr_model_mcm())
    wavelengths_mcm = [1500e-9, 1600e-9]
    runs_mcm = [_fixture_lane_run(physical, λ, true, SolverParams();
                                  physical_path = physical.physical_path)
                for λ in wavelengths_mcm]
    states_mcm = [_pr_state(r.J) for r in runs_mcm]
    coordinates_mcm = 1e9 .* wavelengths_mcm
    rd = _pr_apply(coordinates_mcm, states_mcm, :poincare;
                   coordinate_label = "Wavelength (nm)")  # default :ribbon595
    @test length(rd) == 6
    @test rd[3].plotattributes[:seriestype] === :scatter3d
    c1, c2, c3 = rd[3].args
    m1_sphere, m2_sphere, m3_sphere = rd[end - 2].args
    # T-PHYSICS: normalized Stokes coordinates obey the Poincaré-sphere
    # identity s₁² + s₂² + s₃² = 1 (the normalized form of
    # S₁² + S₂² + S₃² = S₀² for a pure polarization state).
    radius_expected = 1.0
    @test all(
        sqrt(c1[i]^2 + c2[i]^2 + c3[i]^2) ≈ radius_expected
        for i in eachindex(c1, c2, c3))
    @test all(
        sqrt(m1_sphere[i]^2 + m2_sphere[i]^2 + m3_sphere[i]^2) ≈
            radius_expected
        for i in eachindex(m1_sphere, m2_sphere, m3_sphere))
    for particles in (:swarm, :minmax, :ribbon595)
        rd = _pr_apply(coordinates_mcm, states_mcm, :poincare;
                       coordinate_label = "Wavelength (nm)", particles = particles)
        @test length(rd) == 6
    end
    rd = _pr_apply(coordinates_mcm, states_mcm, :poincare;
                       coordinate_label = "Wavelength (nm)", particles = :mean)
    @test length(rd) == 5

    rd = _pr_apply(coordinates_mcm, states_mcm, :poincare;
                   coordinate_label = "Wavelength (nm)", projection = :equatorial)
    @test length(rd) == 5
    @test all(length(series.args) == 2 for series in rd)
    @test rd[2].plotattributes[:seriestype] === :scatter
    m1_equatorial, m2_equatorial = rd[end - 2].args
    @test m1_equatorial ≈ m1_sphere
    @test m2_equatorial ≈ m2_sphere

    @test_throws ArgumentError _pr_apply(coordinates, states, :poincare;
                                         projection = :not_a_projection)
    @test_throws ArgumentError _pr_apply(coordinates_mcm, states_mcm, :poincare;
                                         particles = :bogus)
end

@testset "ellipse recipe" begin
    f = _pr_fiber()
    runs = [_fixed_budget_run(f, λ, true, SolverParams()) for λ in _pr_LAMBDAS]
    states = [_pr_state(run.J) for run in runs]
    coordinates = 1e9 .* _pr_LAMBDAS

    # One path series per case, plus one trace-identifier annotation. The
    # CW/CCW sense is reported via the figure title, not an in-plot
    # annotation (Plots.jl 3D text doesn't track camera rotation; the
    # 2D ellipse plot has no such issue, but the same caption convention
    # is used here for consistency with the Poincaré pole labels).
    rd = _pr_apply(coordinates, states, :ellipse;
                   coordinate_label = "Wavelength (nm)")
    @test length(rd) == length(_pr_LAMBDAS) + 1
    @test rd[1].plotattributes[:label] == "(a)"
    @test rd[1].plotattributes[:_bifrost_ellipse_trace] == 1
    @test occursin("(a)", rd[end].plotattributes[:series_annotations][1])

    # The recipe preserves the caller's title verbatim.
    attrs = Dict{Symbol,Any}(:title => "Output state",
                              :coordinate_label => "Wavelength (nm)")
    RecipesBase.apply_recipe(attrs, coordinates, states, :ellipse)
    @test attrs[:title] == "Output state"

    # A caller-supplied label is prefixed with the trace identifier.
    rd = _pr_apply(coordinates, states, :ellipse;
                   coordinate_label = "Wavelength (nm)", label = "R34")
    @test rd[1].plotattributes[:label] == "(a) R34"
    @test rd[1].plotattributes[:legend] === :bottomright

    # An explicit legend choice still overrides the labeled-trace default.
    rd = _pr_apply(coordinates, states, :ellipse;
                   coordinate_label = "Wavelength (nm)", label = "R34", legend = false)
    @test rd[1].plotattributes[:legend] === false

    @test_throws ArgumentError _pr_apply(coordinates, states, :ellipse;
                                         particles = :bogus)

    physical = _fixture_realizations(_pr_model_mcm())
    wavelengths_mcm = [1500e-9, 1600e-9]
    runs_mcm = [_fixture_lane_run(physical, λ, true, SolverParams();
                                  physical_path = physical.physical_path)
                for λ in wavelengths_mcm]
    states_mcm = [_pr_state(r.J) for r in runs_mcm]
    coordinates_mcm = 1e9 .* wavelengths_mcm
    n = length(wavelengths_mcm)

    # :mean (default for :ellipse): one nominal curve per case.
    rd = _pr_apply(coordinates_mcm, states_mcm, :ellipse;
                   coordinate_label = "Wavelength (nm)")
    @test length(rd) == n + 1

    # :swarm / :minmax / :ribbon595: one series per case (a faint
    # multi-particle path, or a filled band), plus the trace marker.
    for particles in (:swarm, :minmax, :ribbon595)
        rd = _pr_apply(coordinates_mcm, states_mcm, :ellipse;
                       coordinate_label = "Wavelength (nm)", particles = particles)
        @test length(rd) == n + 1
    end
end

@testset "ellipse trace letters" begin
    ext = _pr_ext()
    @test ext._trace_letter(1) == "a"
    @test ext._trace_letter(26) == "z"
    @test ext._trace_letter(27) == "aa"
    @test_throws ArgumentError ext._trace_letter(0)

    # T-GUARDRAIL: Plots moves recipe-private metadata into
    # `:extra_kwargs` when it finalizes a series. An overlaid ellipse must
    # therefore recover the next trace letter from that nested dictionary.
    f = _pr_fiber()
    runs = [_fixed_budget_run(f, λ, true, SolverParams()) for λ in _pr_LAMBDAS]
    states = [_pr_state(run.J) for run in runs]
    coordinates = 1e9 .* _pr_LAMBDAS
    prior_plot = (
        series_list = [(
            plotattributes = Dict{Symbol,Any}(
                :extra_kwargs => Dict{Symbol,Any}(
                    :_bifrost_ellipse_trace => 1)),
        )],
    )
    attrs = Dict{Symbol,Any}(
        :plot_object => prior_plot, :title => "Overlay", :label => "R16",
        :coordinate_label => "Wavelength (nm)")
    rd = RecipesBase.apply_recipe(attrs, coordinates, states, :ellipse)
    @test rd[1].plotattributes[:label] == "(b) R16"
    @test rd[end].plotattributes[:series_annotations] == ["(b)"]
    @test attrs[:title] == "Overlay"
end

@testset "cross-section report recipe" begin
    r = cross_section_report(_pr_XS)
    # The recipe prints the property table to stdout as a side effect
    # (core's generic `show(io, MIME"text/plain", ...)` governs plain
    # REPL display instead — the two aren't the same method, so the
    # extension can't also override MIME show without colliding with
    # core's precompiled method table); capture stdout to check the
    # table instead of discarding it.
    rd, txt = mktemp() do path, io
        result = redirect_stdout(io) do
            _pr_apply(r)
        end
        flush(io)
        return result, read(path, String)
    end
    subplots = sort(unique(d.plotattributes[:subplot] for d in rd))
    @test subplots == [1, 2]
    # Panel 1: cladding + core + arrow annotations + dashed A_eff circle.
    @test count(d -> d.plotattributes[:subplot] == 1, rd) == 4
    # Panel 2: axis guide + ellipse shape + tilt line.
    @test count(d -> d.plotattributes[:subplot] == 2, rd) == 3
    @test length(rd) == 7
    @test occursin("Guided mode", txt)
    @test occursin("Dispersion & birefringence", txt)
end

@testset "cross-section report recipe prints a cutoff bound" begin
    # A cutoff below the germania window prints as a bound, in words.
    xs = StepIndexCrossSection(
        SilicaGermaniaGlass(0.036), SilicaGermaniaGlass(0.0), 7.5e-6, 125e-6)
    r = cross_section_report(xs)
    txt = mktemp() do path, io
        redirect_stdout(() -> _pr_apply(r), io)
        flush(io)
        return read(path, String)
    end
    @test occursin("λ_cutoff = below 1.3e-06 m", txt)
end

# -------------------------------------------------------------------
# Path centerline recipes (Fiber / FiberModel / bare path types).
# A non-empty segment-boundary list always collapses to exactly one
# series (all points in one scatter3d trace), so the counts below depend
# only on which overlays are present, never on point counts.
# -------------------------------------------------------------------

# Same geometry as `_pr_fiber()` but left unbuilt, for the PathBuilder and Path
# dispatch paths.
function _pr_builder()
    sb = PathBuilder()
    straight!(sb; length = 0.15, twist = 2.0)
    bend!(sb; radius = 0.05, angle = π / 2, axis_angle = 0.0)
    return sb
end

function _pr_labeled_fiber()
    sb = PathBuilder()
    straight!(sb; length = 0.15, twist = 2.0, meta = [Nickname("straight")])
    bend!(sb; radius = 0.05, angle = π / 2, axis_angle = 0.0)
    return Fiber(sb; cross_section = _pr_XS)
end

# Straight, two rotators at one point (the second a Nickname'd "hinge"), a bend, one
# more rotator, a straight.
function _pr_rotator_builder(; bend_radius = 0.05)
    sb = PathBuilder()
    straight!(sb; length = 0.15)
    rotator!(sb, Canonical.hwp(π / 8))
    rotator!(sb, Canonical.hwp(π / 5); meta = [Nickname("hinge")])
    bend!(sb; radius = bend_radius, angle = π / 2, axis_angle = 0.0)
    rotator!(sb, Canonical.hwp(π / 7))
    straight!(sb; length = 0.1)
    return sb
end

# T-GUARDRAIL: rotator sites are marked on the nominal path only, one diamond series
# whose points sit at `position(path, u)`, labelled through `hover`.
@testset "path recipe marks rotators" begin
    # No rotators: no extra series (counts pinned by "path centerline recipe").
    @test length(_pr_apply(_pr_fiber())) == 4

    path = build(_pr_rotator_builder())
    sites = Bifrost.FiberPath._rotator_sites(path)
    @test length(sites) == 2
    @test length(last(sites[1])) == 2

    rd = _pr_apply(path)
    @test length(rd) == 5
    mark = rd[3]   # after boundaries and centerline, before the endpoints
    @test mark.plotattributes[:markershape] === :diamond
    # Site 1 holds a plain rotator and the "hinge"; not all are named.
    @test mark.plotattributes[:hover] == ["2 rotators", "rotator"]
    x, y, z = mark.args
    @test length(x) == 2
    for (k, (u, _)) in enumerate(sites)
        @test [x[k], y[k], z[k]] ≈
              collect(Float64, Bifrost.PathGeometry.position(path, u))
    end
    @test !haskey(mark.plotattributes, :series_annotations)

    # Nicknames join only when every rotator at the site has one.
    sb = PathBuilder()
    straight!(sb; length = 0.1)
    rotator!(sb, Canonical.hwp(π / 8); meta = [Nickname("a")])
    rotator!(sb, Canonical.hwp(π / 5); meta = [Nickname("b")])
    straight!(sb; length = 0.1)
    rd = _pr_apply(build(sb))
    @test rd[3].plotattributes[:hover] == ["a, b"]

    # T-GUARDRAIL: a static renderer keeps the rotator diamond and omits hover
    # metadata on both the named centerline and the rotator site.
    straight!(sb; length = 0.1, meta = [Nickname("tail")])
    static = _pr_ext()._path_series!(Dict{Symbol,Any}(), build(sb);
                                     supports_hover = false)
    @test any(r -> get(r.plotattributes, :markershape, nothing) === :diamond, static)
    @test all(r -> !haskey(r.plotattributes, :hover), static)

    # Opting out removes the series.
    @test length(_pr_apply(path; rotators = false)) == 4

    # A swarm draws markers for the nominal path only.
    pm = PathModel()
    straight!(pm; length = 0.15)
    rotator!(pm, Canonical.hwp(π / 8); meta = [Nickname("hinge")])
    bend!(pm; radius = Particles(_pr_RADII), angle = π / 2, axis_angle = 0.0)
    labframe!(pm)
    model = FiberModel(pm; cross_section = _pr_XS, T_ref_K = 250.0)
    rdm = _pr_apply(model; particles = :swarm)
    @test length(rdm) == 5 + length(_pr_RADII)
    marks = [r for r in rdm
             if get(r.plotattributes, :markershape, nothing) === :diamond]
    @test length(marks) == 1
    @test marks[1].plotattributes[:hover] == ["hinge"]
    @test length(_pr_apply(model)) == 5
end

@testset "path centerline recipe" begin
    # T-GUARDRAIL: default keywords on an unlabeled Fiber draw the boundary
    # markers, the main centerline, and both endpoint markers.
    rd = _pr_apply(_pr_fiber())
    @test length(rd) == 4
    # No segment carries a Nickname, so there is nothing to hover over and
    # the attribute is left unset — backends without hover support (GR)
    # warn about it, so an empty one is worse than none.
    @test !haskey(rd[2].plotattributes, :hover)

    # Every optional overlay off leaves just the centerline, solid-coloured
    # by default (arc_length_color defaults to false).
    rd = _pr_apply(_pr_fiber(); segment_boundaries = false, endpoints = false,
                   labels = false)
    @test length(rd) == 1
    @test !haskey(rd[1].plotattributes, :line_z)
    @test !haskey(rd[1].plotattributes, :hover)
    @test rd[1].plotattributes[:linecolor] === :steelblue

    # T-GUARDRAIL: physically true-to-scale axes come from a manual Plotly
    # scene aspectratio through extra_kwargs, not Plots.jl's `aspect_ratio`
    # attribute — on a 3D Plotly scene that forces a literal pixel cube
    # whatever the data's proportions. Axis limits are explicit and
    # non-degenerate.
    @test !haskey(rd[1].plotattributes, :aspect_ratio)
    for lims in (:xlims, :ylims, :zlims)
        lo, hi = rd[1].plotattributes[lims]
        @test hi > lo
    end
    scene = rd[1].plotattributes[:extra_kwargs][:subplot][:scene]
    @test scene[:aspectmode] == "manual"
    ar = scene[:aspectratio]
    @test ar[:x] > 0 && ar[:y] > 0 && ar[:z] > 0
    @test maximum((ar[:x], ar[:y], ar[:z])) ≈ 1.0

    # arc_length_color switches to a line_z colormap instead.
    rd = _pr_apply(_pr_fiber(); arc_length_color = true,
                   segment_boundaries = false, endpoints = false, labels = false)
    @test haskey(rd[1].plotattributes, :line_z)
    @test rd[1].plotattributes[:colorbar_title] == "arc length s (m)"

    # T-GUARDRAIL: a Nickname'd segment attaches per-sample-point hover text
    # directly to the centerline series — not a separate marker series with
    # `series_annotations`, which renders as page-level text on a 3D series
    # and corrupts the whole figure's layout under Plotly. Hovering anywhere
    # along the segment's stretch of curve names it, not just one anchor.
    rd = _pr_apply(_pr_labeled_fiber())
    @test length(rd) == 4
    main_series = rd[2]
    hover = main_series.plotattributes[:hover]
    @test hover isa AbstractVector
    @test "straight" in hover
    @test all(h -> h in ("", "straight"), hover)
    x, _, _ = main_series.args
    @test length(hover) == length(x)
    @test !haskey(main_series.plotattributes, :series_annotations)

    # frame_at adds a tangent/e1/e2 triad (3 series) per requested arc length.
    rd = _pr_apply(_pr_fiber(); frame_at = [0.0, 0.05],
                   segment_boundaries = false, endpoints = false, labels = false)
    @test length(rd) == 1 + 2 * 3
    # T-GUARDRAIL: rotating a planar path must keep every frame tip in view.
    @test rd[2].plotattributes[:linecolor] === :orange
    @test all(rd[2:end]) do arm
        all(zip(arm.args, (:xlims, :ylims, :zlims))) do (points, axis)
            lo, hi = arm.plotattributes[axis]
            all(x -> lo <= x <= hi, points)
        end
    end

    # The unbuilt PathBuilder and the built Path resolve and render like the
    # equivalent Fiber.
    @test length(_pr_apply(_pr_builder())) == 4
    @test length(_pr_apply(build(_pr_builder()))) == 4

    # An ensemble FiberModel draws only the nominal realization by default...
    @test length(_pr_apply(_pr_model_mcm())) == 4
    @test length(_pr_apply(_pr_model_mcm(); particles = :mean)) == 4
    # ...and overlays faint per-realization centerlines under :swarm, capped
    # by max_cloud_points.
    @test length(_pr_apply(_pr_model_mcm(); particles = :swarm)) ==
          4 + length(_pr_RADII)
    @test length(_pr_apply(_pr_model_mcm(); particles = :swarm,
                           max_cloud_points = 2)) == 6
    # A deterministic input has no ensemble to draw, so :swarm is a no-op.
    @test length(_pr_apply(_pr_fiber(); particles = :swarm)) == 4
    @test_throws ArgumentError _pr_apply(_pr_fiber(); particles = :ribbon595)

    # T-GUARDRAIL: a Fiber whose path was stripped (e.g. by a spectrum
    # struct that keeps only cross_section/T_ref_K) fails loudly rather
    # than deep inside sample_path.
    stripped = Fiber(nothing, _pr_XS, 293.15, 0.0, 1.0)
    @test_throws ArgumentError _pr_apply(stripped)
end
