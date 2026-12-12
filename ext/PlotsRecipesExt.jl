# Plots.jl recipes for numerical values and physical geometry. Loaded automatically
# when both Bifrost and RecipesBase are in the session (weak-dependency package
# extension; see Project.toml [extensions]).
#
# MCM `Particles` observables render per the `particles::Symbol` kwarg
# (`:mean`, `:ribbon595` (default), `:minmax`, `:swarm`); the supported subset
# and rendering differ by recipe (see each `@recipe` below).
#
# - `plot(report::CrossSectionReport)` — two square panels (to-scale
#   cross-section schematic and ellipticity cartoon); the numeric properties
#   print as a two-column table alongside the graphics (core's generic
#   `Base.show(io, ::MIME"text/plain", ...)` still governs plain REPL display).
# - `plot(spec::NonlinearGainSpectrum)` / `plot(spec::NonlinearIntensitySpectrum)`
#   — a swept-offset `nl_gain`/`nl_intensity` result, with the offset axis shown
#   in THz for Raman and GHz for Brillouin; MCM `Particles` results reduce to
#   an ensemble mean trace with the per-offset spread drawn as a ribbon.
#
# - `plot(fiber::Fiber)` / `plot(model::FiberModel)` / `plot(path)` — the 3D
#   centerline, where `path` is a built `Path` or an unbuilt `PathBuilder` (built
#   on the spot). Overlay two paths on one axes with `plot(f1); plot!(f2)`, or set
#   them side by side with `plot(plot(f1), plot(f2); layout = (1, 2))`. Keywords:
#   `fidelity`, `s_range`, `segment_boundaries`, `endpoints`, `rotators`, `labels`,
#   `frame_at`, `arc_length_color`. An uncertain `FiberModel` draws individual realizations
#   behind the nominal path under `particles = :swarm` (`:mean`, the default,
#   draws the nominal path alone). Physically true-to-scale axes are set
#   through a Plotly-specific `extra_kwargs` pass-through; other 3D backends
#   ignore it and use their own aspect handling.
module PlotsRecipesExt

using Bifrost: Bifrost, CrossSectionReport, CutoffWavelengthBound,
               StepIndexCrossSection, NonlinearGainSpectrum,
               NonlinearIntensitySpectrum, Fiber, FiberModel, scalarize,
               particle_count, _mcm_pmean, _mcm_pmin, _mcm_pmax,
               _mcm_is_particles
using Bifrost.FiberPath: _nominal_realization, _rotator_sites
using Bifrost.PathGeometry: Path, PathBuilder, build, sample_path, s_end,
    bishop_frame, bounding_box, position, segment_nickname, _expand,
    _collect_segment_boundaries,
    _segment_nickname_intervals
using Bifrost.PolarizationMath: PolState, PolOperator, JonesVector, JonesMatrix,
    MuellerMatrix, StokesVector, stokes, jones, mueller, dop, azimuth_ellipticity,
    mueller_to_axis_angle
using RecipesBase
using LinearAlgebra: dot, cross
using MonteCarloMeasurements: AbstractParticles, pmean, pstd, pquantile, pminimum, pmaximum
using Printf: @sprintf

# ---------------------------------------------------------------------------
# MCM helpers (plot-time only; detection reuses the core helper)
# ---------------------------------------------------------------------------

_is_mcm(x) = Bifrost._mcm_is_particles(x)
_is_mcm_vector(y) = !isempty(y) && _is_mcm(first(y))

_nominal(x) = _is_mcm(x) ? pmean(x) : Float64(x)
_nominal_vector(y) = Float64[_nominal(x) for x in y]

_fmt(x::Bool) = string(x)
function _fmt(x)
    _is_mcm(x) && return @sprintf("%.6g ± %.3g", pmean(x), pstd(x))
    return @sprintf("%.6g", Float64(x))
end

# ---------------------------------------------------------------------------
# particles::Symbol modifier — validated per recipe against its own supported
# subset, so an unsupported value names exactly what is available there.
# ---------------------------------------------------------------------------

function _check_particles(particles::Symbol, supported::Tuple, where_str::String)
    particles in supported && return particles
    throw(ArgumentError(
        "particles = $(repr(particles)) is not supported for $where_str; " *
        "expected one of " * join(map(repr, supported), ", ") * "."))
end

# ---------------------------------------------------------------------------
# xy / ribbon: numerical observables vs explicit coordinates.
# ---------------------------------------------------------------------------

const _XY_PARTICLES_MODES = (:mean, :ribbon595, :minmax, :swarm)

function _driving_convert(x::AbstractVector, sweep_kind::Symbol)
    sweep_kind === :wavelength && return 1e9 .* x
    return x
end

function _driving_label_with_units(label::String, sweep_kind::Symbol)
    sweep_kind === :wavelength && return "Wavelength (nm)"
    return label
end

# One point per case, per particle: for case i's Particles value y[i], every
# particle realization plotted at driving value x[i].
function _swarm_points(x::AbstractVector, y::AbstractVector)
    xs = Float64[]; ys = Float64[]
    for i in eachindex(y)
        vals = y[i].particles
        append!(ys, vals)
        append!(xs, fill(x[i], length(vals)))
    end
    return xs, ys
end

# Applies default plot attributes (only if not already set by the caller,
# mirroring `-->`), validates/dispatches on `particles`, and returns
# `(x, mid, swarm_xy_or_nothing)`; ribbon bounds (if any) are written directly
# into `plotattributes[:ribbon]`.
function _xy_prepare!(
    plotattributes::AbstractDict,
    s,
    y::AbstractVector,
    yguide_str::String,
    label_str::String,
    particles::Symbol;
    ylims_range = nothing,
)
    x_nominal = _nominal_vector(s.driving_values)
    x = _driving_convert(x_nominal, s.sweep_kind)
    get!(plotattributes, :seriestype, :path)
    get!(plotattributes, :linewidth, 2)
    get!(plotattributes, :xguide, _driving_label_with_units(s.sweep_label, s.sweep_kind))
    get!(plotattributes, :yguide, yguide_str)
    get!(plotattributes, :label, label_str)
    get!(plotattributes, :legend, :bottomright)
    ylims_range !== nothing && get!(plotattributes, :ylims, ylims_range)

    if !_is_mcm_vector(y)
        return x, Float64.(y), nothing
    end

    _check_particles(particles, _XY_PARTICLES_MODES, "an xy/ribbon recipe")
    mid = _nominal_vector(y)
    swarm = particles === :swarm ? _swarm_points(x, y) : nothing
    if particles === :ribbon595
        lo = Float64[pquantile(v, 0.05) for v in y]
        hi = Float64[pquantile(v, 0.95) for v in y]
        plotattributes[:ribbon] = (mid .- lo, hi .- mid)
        plotattributes[:fillalpha] = get(plotattributes, :fillalpha, 0.25)
    elseif particles === :minmax
        lo = Float64[pminimum(v) for v in y]
        hi = Float64[pmaximum(v) for v in y]
        plotattributes[:ribbon] = (mid .- lo, hi .- mid)
        plotattributes[:fillalpha] = get(plotattributes, :fillalpha, 0.25)
    end
    return x, mid, swarm
end

# Plot numerical samples against caller-supplied coordinates and display units.
# The explicit kind avoids intercepting ordinary two-vector Plots recipes.
@recipe function f(coordinates::AbstractVector{<:Real}, values::Vector{<:AbstractParticles},
                   kind::Symbol)
    kind === :samples || throw(ArgumentError("numeric plot kind must be :samples"))
    !isempty(coordinates) && length(coordinates) == length(values) ||
        throw(ArgumentError("coordinates and values must be nonempty and have equal lengths"))
    coordinate_label = String(pop!(plotattributes, :coordinate_label, "Coordinate"))
    data = (; driving_values = coordinates, sweep_kind = :parameter,
              sweep_label = coordinate_label)
    particles = pop!(plotattributes, :particles, :ribbon595)
    x, mid, swarm = _xy_prepare!(plotattributes, data, values, "Value", "", particles)
    if swarm !== nothing
        @series begin
            primary := false
            seriestype := :scatter
            markersize := 1.5; markeralpha := 0.15; markerstrokewidth := 0
            label := ""
            swarm[1], swarm[2]
        end
    end
    x, mid
end

# Keep the Particles specialization above more specific than MCM's own recipe.
@recipe function f(coordinates::AbstractVector{<:Real}, values::AbstractVector{<:Real},
                   kind::Symbol)
    kind === :samples || throw(ArgumentError("numeric plot kind must be :samples"))
    !isempty(coordinates) && length(coordinates) == length(values) ||
        throw(ArgumentError("coordinates and values must be nonempty and have equal lengths"))
    label = String(pop!(plotattributes, :coordinate_label, "Coordinate"))
    xguide --> label
    yguide --> "Value"
    seriestype --> :path
    coordinates, values
end

function _output_scalar_values(states::AbstractVector{<:PolState}, kind::Symbol)
    kind === :dop && return dop.(states)
    kind === :azimuth &&
        return [azimuth_ellipticity(sv).azimuth for sv in states]
    kind === :ellipticity &&
        return [azimuth_ellipticity(sv).ellipticity for sv in states]
    kind === :s1 && return [sv[2] / sv[1] for sv in states]
    kind === :s2 && return [sv[3] / sv[1] for sv in states]
    kind === :s3 && return [sv[4] / sv[1] for sv in states]
    throw(ArgumentError(
        "Unknown output-state component $(repr(kind)); expected one of :dop, " *
        ":azimuth, :ellipticity, :s1, :s2, :s3."))
end

function _output_scalar_label(kind::Symbol)
    kind === :dop && return "Degree of polarization"
    kind === :azimuth && return "azimuth (°)"
    kind === :ellipticity && return "ellipticity (°)"
    return "Normalized Stokes " * uppercase(String(kind))
end

function _output_scalar_convert(y::AbstractVector, kind::Symbol)
    kind === :azimuth && return (180 / π) .* y
    kind === :ellipticity && return (180 / π) .* y
    return y
end

function _output_scalar_ylims(kind::Symbol)
    kind in (:dop, :s1, :s2, :s3) && return (-1.0, 1.0)
    return nothing
end

# Sequential phase-unwrap at the azimuth's own period: `azimuth_ellipticity`
# confines ψ to (-π/2, π/2] via atan(·)/2, so consecutive samples are brought
# within half that period of one another instead of the 2π used for a
# full-turn phase.
const _AZIMUTH_UNWRAP_PERIOD = π

function _unwrap_azimuth!(y::AbstractVector, period::Real = _AZIMUTH_UNWRAP_PERIOD)
    for i in 2:length(y)
        k = round(_nominal(y[i] - y[i-1]) / period)
        iszero(k) || (y[i] -= k * period)
    end
    return y
end

# Numerical polarization values and their explicit coordinates do not need a
# propagation-result wrapper. The caller supplies display units and the label.
@recipe function f(coordinates::AbstractVector{<:Real},
                   states::AbstractVector{<:PolState}, kind::Symbol)
    !isempty(coordinates) && length(coordinates) == length(states) ||
        throw(ArgumentError("coordinates and polarization states must be nonempty and have equal lengths"))
    label = String(pop!(plotattributes, :coordinate_label, "Coordinate"))
    data = (; driving_values = coordinates, output_state = stokes.(states),
             sweep_kind = :parameter, sweep_label = label)
    view = (; result = data)
    unwrap = pop!(plotattributes, :unwrap, false)
    unwrap && kind !== :azimuth &&
        throw(ArgumentError("unwrap = true requires kind = :azimuth"))
    if kind === :poincare
        append!(series_list, _poincare_series!(plotattributes, view))
        nothing
    elseif kind === :ellipse
        append!(series_list, _ellipse_series!(plotattributes, view))
        nothing
    else
        y = _output_scalar_values(data.output_state, kind)
        unwrap && _unwrap_azimuth!(y)
        values = _output_scalar_convert(y, kind)
        particles = pop!(plotattributes, :particles, :ribbon595)
        x, mid, swarm = _xy_prepare!(plotattributes, data, values,
            _output_scalar_label(kind), String(kind), particles;
            ylims_range = _output_scalar_ylims(kind))
        if swarm !== nothing
            @series begin
                primary := false
                seriestype := :scatter
                markersize := 1.5; markeralpha := 0.15; markerstrokewidth := 0
                label := ""
                swarm[1], swarm[2]
            end
        end
        x, mid
    end
end

# ---------------------------------------------------------------------------
# Poincaré sphere: sweep trajectory, kind = :poincare
# ---------------------------------------------------------------------------

const _POINCARE_PARTICLES_MODES = (:mean, :ribbon595, :minmax, :swarm)

function _stokes_xyz(states::AbstractVector{<:PolState})
    sv = stokes.(states)
    S1 = [v[2] / v[1] for v in sv]
    S2 = [v[3] / v[1] for v in sv]
    S3 = [v[4] / v[1] for v in sv]
    return S1, S2, S3
end

# The component-wise ensemble mean generally lies inside the Poincaré sphere:
# averaging pure states produces a partially polarized Stokes vector. The
# trajectory represents the ensemble's mean polarization direction, so project
# that mean radially back onto the unit sphere. A zero mean has no direction
# and therefore cannot be represented by a point on the sphere.
function _poincare_nominal_direction_xyz(S1, S2, S3)
    mcm = _is_mcm_vector(S1)
    m1 = mcm ? _nominal_vector(S1) : Float64.(S1)
    m2 = mcm ? _nominal_vector(S2) : Float64.(S2)
    m3 = mcm ? _nominal_vector(S3) : Float64.(S3)
    for i in eachindex(m1, m2, m3)
        radius = sqrt(m1[i]^2 + m2[i]^2 + m3[i]^2)
        radius > 0 || throw(DomainError(
            radius, "ensemble mean polarization has no direction at case $i"))
        m1[i] /= radius
        m2[i] /= radius
        m3[i] /= radius
    end
    return m1, m2, m3
end

# One combined translucent sphere: a single :surface series whose mesh lines
# double as the "wireframe" (rendered via the surface's own line styling
# rather than a separate overlay series), plus the three principal great
# circles (S1 = 0, S2 = 0, S3 = 0 planes), joined into one NaN-separated
# path3d series.
function _sphere3d_shell_geometry()
    θ = range(0.0, π; length = 40)
    φ = range(0.0, 2π; length = 40)
    sphere = ([sin(t) * cos(p) for t in θ, p in φ],
              [sin(t) * sin(p) for t in θ, p in φ],
              [cos(t) for t in θ, p in φ])

    t = range(0.0, 2π; length = 121)
    n = length(t)
    xs = Float64[]; ys = Float64[]; zs = Float64[]
    append!(xs, cos.(t)); append!(ys, sin.(t)); append!(zs, zeros(n))
    push!(xs, NaN); push!(ys, NaN); push!(zs, NaN)
    append!(xs, cos.(t)); append!(ys, zeros(n)); append!(zs, sin.(t))
    push!(xs, NaN); push!(ys, NaN); push!(zs, NaN)
    append!(xs, zeros(n)); append!(ys, cos.(t)); append!(zs, sin.(t))
    return sphere, (xs, ys, zs)
end

# The S1-S2 unit circle (equatorial great circle).
function _equatorial_shell_geometry()
    t = range(0.0, 2π; length = 181)
    return cos.(t), sin.(t)
end

function _particle_cloud(S1, S2, S3, x_nominal, max_points::Int)
    p1 = Float64[]; p2 = Float64[]; p3 = Float64[]; zc = Float64[]
    for i in eachindex(S1)
        v1 = S1[i].particles; v2 = S2[i].particles; v3 = S3[i].particles
        append!(p1, v1); append!(p2, v2); append!(p3, v3)
        append!(zc, fill(x_nominal[i], length(v1)))
    end
    stride = max(1, cld(length(p1), max_points))
    idx = 1:stride:length(p1)
    return p1[idx], p2[idx], p3[idx], zc[idx]
end

# Particles hitting a per-case per-axis extreme (min/max of S1, S2, or S3),
# shown across every case as small markers.
function _minmax_cloud(S1, S2, S3, x_nominal)
    ncases = length(S1)
    idxs = Set{Int}()
    for i in 1:ncases
        push!(idxs, argmin(S1[i].particles)); push!(idxs, argmax(S1[i].particles))
        push!(idxs, argmin(S2[i].particles)); push!(idxs, argmax(S2[i].particles))
        push!(idxs, argmin(S3[i].particles)); push!(idxs, argmax(S3[i].particles))
    end
    p1 = Float64[]; p2 = Float64[]; p3 = Float64[]; zc = Float64[]
    for p in idxs, i in 1:ncases
        push!(p1, S1[i].particles[p]); push!(p2, S2[i].particles[p])
        push!(p3, S3[i].particles[p]); push!(zc, x_nominal[i])
    end
    return p1, p2, p3, zc
end

# Cloud subsampled to particles whose mean radial deviation from each case's
# nominal point falls within the 5-95% band across the ensemble.
function _ribbon_cloud(S1, S2, S3, x_nominal, max_points::Int)
    nparticles = length(first(S1).particles)
    ncases = length(S1)
    dev = zeros(nparticles)
    for i in 1:ncases
        m1 = pmean(S1[i]); m2 = pmean(S2[i]); m3 = pmean(S3[i])
        for p in 1:nparticles
            dev[p] += sqrt((S1[i].particles[p] - m1)^2 + (S2[i].particles[p] - m2)^2 +
                           (S3[i].particles[p] - m3)^2)
        end
    end
    dev ./= ncases
    sorted = sort(dev)
    lo_v = sorted[clamp(round(Int, 0.05 * nparticles), 1, nparticles)]
    hi_v = sorted[clamp(round(Int, 0.95 * nparticles), 1, nparticles)]
    keep = [p for p in 1:nparticles if lo_v <= dev[p] <= hi_v]
    p1 = Float64[]; p2 = Float64[]; p3 = Float64[]; zc = Float64[]
    for i in 1:ncases, p in keep
        push!(p1, S1[i].particles[p]); push!(p2, S2[i].particles[p])
        push!(p3, S3[i].particles[p]); push!(zc, x_nominal[i])
    end
    stride = max(1, cld(length(p1), max_points))
    idx = 1:stride:length(p1)
    return p1[idx], p2[idx], p3[idx], zc[idx]
end

function _poincare_cloud_points(S1, S2, S3, x_nominal, particles::Symbol,
                                max_cloud_points::Int)
    _check_particles(particles, _POINCARE_PARTICLES_MODES, ":poincare")
    particles === :mean && return nothing
    particles === :swarm && return _particle_cloud(S1, S2, S3, x_nominal, max_cloud_points)
    particles === :minmax && return _minmax_cloud(S1, S2, S3, x_nominal)
    return _ribbon_cloud(S1, S2, S3, x_nominal, max_cloud_points)  # :ribbon595
end

# A manually built `RecipesBase.RecipeData` (as opposed to one produced by
# `@series`) must still carry the accumulated subplot-level attributes
# (title, guides, aspect_ratio, legend, lims, ...) or Plots silently drops
# them: RecipesPipeline reads subplot attributes off of each series' own
# attribute dict, and `@series` achieves that by snapshotting
# `plotattributes` into every series it creates. `merge` reproduces that
# snapshot here; `overrides` (this series' own keys) wins over the shared
# ones.
_rd(plotattributes, overrides::AbstractDict, args) =
    RecipesBase.RecipeData(merge(plotattributes, overrides), args)

# Hides axes, ticks, gridlines, and axis labels — the Poincaré sphere reads
# entirely through the shell geometry. `framestyle := :none` alone leaves
# GR's 3D tick marks/labels behind; only emptying `*ticks` too clears them.
function _hide_axes_sphere3d!(plotattributes)
    plotattributes[:framestyle] = :none
    plotattributes[:grid] = false
    plotattributes[:xguide] = ""
    plotattributes[:yguide] = ""
    plotattributes[:zguide] = ""
    plotattributes[:xticks] = Float64[]
    plotattributes[:yticks] = Float64[]
    plotattributes[:zticks] = Float64[]
    return nothing
end

function _hide_axes_equatorial!(plotattributes)
    plotattributes[:framestyle] = :none
    plotattributes[:grid] = false
    plotattributes[:xguide] = ""
    plotattributes[:yguide] = ""
    plotattributes[:xticks] = Float64[]
    plotattributes[:yticks] = Float64[]
    return nothing
end

# MCM cloud + nominal trajectory + bold start/end markers for the 3D sphere.
# Driving values are converted to display units (e.g. nm for a wavelength
# sweep) since they drive both the trajectory's color and the colorbar the
# cloud shares with it.
function _poincare_trajectory_series_sphere3d!(
        series_list, plotattributes, s, particles, max_cloud_points)
    S1, S2, S3 = _stokes_xyz(s.output_state)
    x_nominal = _nominal_vector(s.driving_values)
    x_color = _driving_convert(x_nominal, s.sweep_kind)
    mcm = _is_mcm_vector(S1)

    if mcm
        cloud = _poincare_cloud_points(S1, S2, S3, x_color, particles,
                                       Int(max_cloud_points))
        if cloud !== nothing
            c1, c2, c3, cz = cloud
            push!(series_list, _rd(plotattributes,
                Dict{Symbol,Any}(:primary => false,
                                  :seriestype => :scatter3d,
                                  :markersize => 1.5, :markeralpha => 0.15,
                                  :markerstrokewidth => 0, :marker_z => cz,
                                  :colorbar => false, :label => ""),
                (c1, c2, c3)))
        end
    end

    m1, m2, m3 = _poincare_nominal_direction_xyz(S1, S2, S3)

    # Plots resolves a subplot's `colorbar`/`colorbar_title`/`clims` from
    # whichever series is *last*, not a union of every series' setting — so
    # the trailing start/end markers must repeat them too, or they'd silently
    # turn the colorbar off (or widen its range to the auto default).
    colorbar_title = _driving_label_with_units(s.sweep_label, s.sweep_kind)
    clims = extrema(x_color)
    push!(series_list, _rd(plotattributes,
        Dict{Symbol,Any}(:seriestype => :path3d,
                          :linewidth => 6, :line_z => x_color,
                          :seriescolor => :plasma, :clims => clims,
                          :colorbar => true, :colorbar_title => colorbar_title,
                          :label => ""),
        (m1, m2, m3)))
    push!(series_list, _rd(plotattributes,
        Dict{Symbol,Any}(:primary => false,
                          :seriestype => :scatter3d,
                          :markercolor => :green, :markersize => 2, :label => "",
                          :colorbar => true, :colorbar_title => colorbar_title,
                          :clims => clims),
        ([m1[1]], [m2[1]], [m3[1]])))
    push!(series_list, _rd(plotattributes,
        Dict{Symbol,Any}(:primary => false,
                          :seriestype => :scatter3d,
                          :markercolor => :red, :markersize => 2, :label => "",
                          :colorbar => true, :colorbar_title => colorbar_title,
                          :clims => clims),
        ([m1[end]], [m2[end]], [m3[end]])))
    return nothing
end

function _poincare_series!(plotattributes, w)
    projection = pop!(plotattributes, :projection, :sphere3d)
    projection === :sphere3d && return _poincare_series_sphere3d!(plotattributes, w)
    projection === :equatorial && return _poincare_series_equatorial!(plotattributes, w)
    throw(ArgumentError(
        "projection must be :sphere3d or :equatorial, got $(repr(projection))."))
end

function _poincare_series_sphere3d!(plotattributes, w)
    s = w.result
    particles = pop!(plotattributes, :particles, :ribbon595)
    max_cloud_points = pop!(plotattributes, :max_cloud_points, 4000)

    plotattributes[:legend] = get(plotattributes, :legend, false)
    get!(plotattributes, :aspect_ratio, :equal)
    get!(plotattributes, :xlims, (-1.5, 1.5))
    get!(plotattributes, :ylims, (-1.5, 1.5))
    get!(plotattributes, :zlims, (-1.5, 1.5))
    _hide_axes_sphere3d!(plotattributes)

    sphere, circles = _sphere3d_shell_geometry()
    series_list = RecipesBase.RecipeData[]
    push!(series_list, _rd(plotattributes,
        Dict{Symbol,Any}(:primary => false, :seriestype => :surface,
                          :fillalpha => 0.35, :linealpha => 0.4,
                          :linecolor => :steelblue, :fillcolor => :steelblue,
                          :colorbar => false, :showscale => false),
        sphere))
    push!(series_list, _rd(plotattributes,
        Dict{Symbol,Any}(:primary => false, :seriestype => :path3d,
                          :linecolor => :steelblue, :linealpha => 0.8,
                          :linewidth => 1, :label => ""),
        circles))

    _poincare_trajectory_series_sphere3d!(
        series_list, plotattributes, s, particles, max_cloud_points)
    return series_list
end

function _poincare_series_equatorial!(plotattributes, w)
    s = w.result
    particles = pop!(plotattributes, :particles, :ribbon595)
    max_cloud_points = pop!(plotattributes, :max_cloud_points, 4000)

    plotattributes[:legend] = get(plotattributes, :legend, false)
    plotattributes[:aspect_ratio] = :equal
    _hide_axes_equatorial!(plotattributes)

    series_list = RecipesBase.RecipeData[]
    push!(series_list, _rd(plotattributes,
        Dict{Symbol,Any}(:primary => false, :seriestype => :path,
                          :linecolor => :gray, :linealpha => 0.6, :label => ""),
        _equatorial_shell_geometry()))

    _poincare_trajectory_series_equatorial!(
        series_list, plotattributes, s, particles, max_cloud_points)
    return series_list
end

# ---------------------------------------------------------------------------
# Polarization ellipse: kind = :ellipse
# ---------------------------------------------------------------------------

const _ELLIPSE_PARTICLES_MODES = (:mean, :swarm, :minmax, :ribbon595)

# Nominal (Float64) Stokes vector, from a possibly-MCM StokesVector. Averaging
# each component independently does not generally land back on the Poincaré
# sphere (the ensemble mean of several pure states is partially depolarized in
# general), but `_ellipse_xy` needs a pure state (dop = 1) to have a Jones
# vector at all — so the mean (S1, S2, S3) direction is renormalized onto the
# sphere, giving the ellipse of the ensemble's mean polarization *direction*.
function _nominal_stokes(sv::StokesVector)
    s0, s1, s2, s3 = map(_nominal, sv)
    r = sqrt(s1^2 + s2^2 + s3^2)
    if r > 0
        scale = s0 / r
        s1 *= scale; s2 *= scale; s3 *= scale
    end
    return StokesVector([s0, s1, s2, s3])
end

# One particle's realization of a possibly-MCM StokesVector, as a scalar
# StokesVector.
function _particle_stokes(sv::StokesVector, p::Int)
    at(x) = _is_mcm(x) ? x.particles[p] : x
    return StokesVector(map(at, sv))
end

# Ellipse curve for one (scalar) state, from its Jones components. Also
# returns the sense of rotation (CW/CCW/linear).
function _ellipse_xy(x::PolState; n_angles::Int = 91)
    Ex, Ey = jones(x)
    E0x, E0y = abs(Ex), abs(Ey)
    ϕx, ϕy = angle(Ex), angle(Ey)
    θ = range(0.0, 2π; length = n_angles)
    curve_x = E0x .* cos.(ϕx .- θ)
    curve_y = E0y .* cos.(ϕy .- θ)
    sense_val = imag(Ey * conj(Ex))
    sense = abs(sense_val) < 1e-9 * max(E0x * E0y, 1e-12) ? "linear" :
            sense_val > 0 ? "CCW" : "CW"
    return curve_x, curve_y, sense
end

# ---------------------------------------------------------------------------
# Trace identifiers: "(a)", "(b)", ... — one per independent ellipse-recipe
# call (`plot(output(sw), :ellipse)` / `plot!(output(sw2), :ellipse)`), so
# overlaid traces stay distinguishable both in the legend ("(a) R34") and on
# the figure itself (a "(a)" label with a white backing marker sitting on the
# trace). Every ellipse trace is tagged uniformly, single trace included —
# for one trace alone the label just reads "(a) <user label>".
# ---------------------------------------------------------------------------

# 1 -> "a", 2 -> "b", ..., 26 -> "z", 27 -> "aa", ... (spreadsheet-column style,
# so the identifier never runs out regardless of overlay count).
function _trace_letter(idx::Int)
    idx > 0 || throw(ArgumentError("trace index must be positive, got $idx"))
    letters = Char[]
    n = idx
    while n > 0
        n, r = divrem(n - 1, 26)
        pushfirst!(letters, Char(UInt32('a') + r))
    end
    return String(letters)
end

# How many distinct ellipse traces already sit on the plot being built, found
# by counting series previously tagged with `_bifrost_ellipse_trace` (one tag
# value per trace, shared across that trace's own sub-series). Plots moves
# recipe attributes it does not recognize into `:extra_kwargs`, so metadata
# lookup covers both the RecipeData form and the finalized Plots series form.
function _series_metadata(series, key::Symbol, default = nothing)
    attrs = series.plotattributes
    haskey(attrs, key) && return attrs[key]
    extra = get(attrs, :extra_kwargs, nothing)
    extra isa AbstractDict && return get(extra, key, default)
    return default
end

# Falls back to 0 — this is the first trace — when there is no live Plots.jl
# plot object to inspect, e.g. under bare `RecipesBase.apply_recipe` in
# structural tests.
function _ellipse_trace_count(plotattributes)
    plt = get(plotattributes, :plot_object, nothing)
    plt === nothing && return 0
    try
        tags = Set{Int}()
        for series in plt.series_list
            tag = _series_metadata(series, :_bifrost_ellipse_trace)
            tag === nothing || push!(tags, tag)
        end
        return length(tags)
    catch
        return 0
    end
end

# Tags every series of this trace with `_bifrost_ellipse_trace` (for the next
# call's `_ellipse_trace_count`) and appends one "(x)" annotation, backed by a
# small opaque white marker so the letter reads clearly over any trace color,
# anchored at the lowest point of the first case's nominal curve.
function _finish_ellipse_trace!(series_list, trace_idx::Int, letter::String,
                                n_angles::Int, s,
                                plotattributes)
    for rd in series_list
        rd.plotattributes[:_bifrost_ellipse_trace] = trace_idx
    end
    cx1, cy1, = _ellipse_xy(_nominal_stokes(s.output_state[1]); n_angles = n_angles)
    k = argmin(cy1)
    marker_attrs = Dict{Symbol,Any}(:_bifrost_ellipse_trace => trace_idx, :primary => false,
                      :seriestype => :scatter, :markershape => :circle,
                      :markersize => 14, :markercolor => :white,
                      :markerstrokewidth => 0, :markeralpha => 0.85,
                      :series_annotations => ["($letter)"], :label => "")
    push!(series_list, _rd(plotattributes, marker_attrs, ([cx1[k]], [cy1[k]])))
    return series_list
end

function _ellipse_series!(plotattributes, w)
    s = w.result
    n_angles = Int(pop!(plotattributes, :n_angles, 91))
    cmap = pop!(plotattributes, :seriescolor, :plasma)
    show_colorbar = pop!(plotattributes, :colorbar, true)
    particles = pop!(plotattributes, :particles, :mean)
    _check_particles(particles, _ELLIPSE_PARTICLES_MODES, ":ellipse")
    user_label = pop!(plotattributes, :label, nothing)

    get!(plotattributes, :aspect_ratio, :equal)
    get!(plotattributes, :xguide, "Eₓ"); get!(plotattributes, :yguide, "Eᵧ")
    legend_default = user_label === nothing || isempty(user_label) ? false : :bottomright
    plotattributes[:legend] = get(plotattributes, :legend, legend_default)
    plotattributes[:colorbar] = show_colorbar

    trace_idx = _ellipse_trace_count(plotattributes) + 1
    letter = _trace_letter(trace_idx)
    trace_label = user_label === nothing || isempty(user_label) ?
        "($letter)" : "($letter) $user_label"

    x_nominal = _nominal_vector(s.driving_values)
    x_color = _driving_convert(x_nominal, s.sweep_kind)
    colorbar_label = _driving_label_with_units(s.sweep_label, s.sweep_kind)
    series_list = RecipesBase.RecipeData[]

    if particles === :mean || !_is_mcm(s.output_state[1][2])
        for (i, state) in enumerate(s.output_state)
            cx, cy, = _ellipse_xy(_nominal_stokes(state); n_angles = n_angles)
            push!(series_list, _rd(plotattributes,
                Dict{Symbol,Any}(:primary => (i == 1), :seriestype => :path,
                                  :line_z => fill(x_color[i], length(cx)),
                                  :seriescolor => cmap, :clims => extrema(x_color),
                                  :colorbar => (i == 1), :colorbar_title => colorbar_label,
                                  :label => (i == 1 ? trace_label : "")),
                (cx, cy)))
        end
        return _finish_ellipse_trace!(series_list, trace_idx, letter, n_angles, s,
                                      plotattributes)
    end

    n_particles = length(s.output_state[1][2].particles)

    if particles === :swarm
        for (i, state) in enumerate(s.output_state)
            cx = Float64[]; cy = Float64[]
            for p in 1:n_particles
                px, py, = _ellipse_xy(_particle_stokes(state, p); n_angles = n_angles)
                append!(cx, px); push!(cx, NaN)
                append!(cy, py); push!(cy, NaN)
            end
            push!(series_list, _rd(plotattributes,
                Dict{Symbol,Any}(:primary => (i == 1), :seriestype => :path,
                                  :linealpha => 0.1, :linecolor => cmap,
                                  :line_z => fill(x_color[i], length(cx)),
                                  :label => (i == 1 ? trace_label : "")),
                (cx, cy)))
        end
        return _finish_ellipse_trace!(series_list, trace_idx, letter, n_angles, s,
                                      plotattributes)
    end

    # :minmax / :ribbon595 — filled low/high radius band per case.
    for (i, state) in enumerate(s.output_state)
        radii = Float64[]
        for p in 1:n_particles
            px, py, = _ellipse_xy(_particle_stokes(state, p); n_angles = n_angles)
            append!(radii, sqrt.(px .^ 2 .+ py .^ 2))
        end
        per_angle = reshape(radii, n_angles, n_particles)
        if particles === :minmax
            lo = vec(minimum(per_angle; dims = 2))
            hi = vec(maximum(per_angle; dims = 2))
        else # :ribbon595
            lo = [pquantile_vec(view(per_angle, k, :), 0.05) for k in 1:n_angles]
            hi = [pquantile_vec(view(per_angle, k, :), 0.95) for k in 1:n_angles]
        end
        θ = range(0.0, 2π; length = n_angles)
        shape_x = vcat(lo .* cos.(θ), reverse(hi .* cos.(θ)))
        shape_y = vcat(lo .* sin.(θ), reverse(hi .* sin.(θ)))
        push!(series_list, _rd(plotattributes,
            Dict{Symbol,Any}(:primary => (i == 1), :seriestype => :shape,
                              :fillalpha => 0.2, :linealpha => 0.0,
                              :fillcolor => cmap === :plasma ? :steelblue : cmap,
                              :label => (i == 1 ? trace_label : "")),
            (shape_x, shape_y)))
    end
    return _finish_ellipse_trace!(series_list, trace_idx, letter, n_angles, s,
                                  plotattributes)
end

# Plain-vector quantile (no Particles/MonteCarloMeasurements type involved),
# used for the :ellipse :ribbon595 per-angle radius band.
function pquantile_vec(v, q::Real)
    sorted = sort(collect(v))
    n = length(sorted)
    idx = clamp(round(Int, q * (n - 1)) + 1, 1, n)
    return sorted[idx]
end

# MCM cloud + nominal trajectory + bold start/end markers for the independent
# S1-S2 equatorial projection.
function _poincare_trajectory_series_equatorial!(
        series_list, plotattributes, s, particles, max_cloud_points)
    S1, S2, S3 = _stokes_xyz(s.output_state)
    x_nominal = _nominal_vector(s.driving_values)
    x_color = _driving_convert(x_nominal, s.sweep_kind)
    mcm = _is_mcm_vector(S1)

    if mcm
        cloud = _poincare_cloud_points(S1, S2, S3, x_color, particles,
                                       Int(max_cloud_points))
        if cloud !== nothing
            c1, c2, _, cz = cloud
            push!(series_list, _rd(plotattributes,
                Dict{Symbol,Any}(:primary => false, :seriestype => :scatter,
                                  :markersize => 1.5, :markeralpha => 0.15,
                                  :markerstrokewidth => 0, :marker_z => cz,
                                  :colorbar => false, :label => ""),
                (c1, c2)))
        end
    end

    m1, m2, = _poincare_nominal_direction_xyz(S1, S2, S3)

    colorbar_title = _driving_label_with_units(s.sweep_label, s.sweep_kind)
    clims = extrema(x_color)
    push!(series_list, _rd(plotattributes,
        Dict{Symbol,Any}(:seriestype => :path, :linewidth => 6,
                          :line_z => x_color, :seriescolor => :plasma,
                          :clims => clims, :colorbar => true,
                          :colorbar_title => colorbar_title, :label => ""),
        (m1, m2)))
    push!(series_list, _rd(plotattributes,
        Dict{Symbol,Any}(:primary => false, :seriestype => :scatter,
                          :markercolor => :green, :markersize => 2, :label => "",
                          :colorbar => true, :colorbar_title => colorbar_title,
                          :clims => clims),
        ([m1[1]], [m2[1]])))
    push!(series_list, _rd(plotattributes,
        Dict{Symbol,Any}(:primary => false, :seriestype => :scatter,
                          :markercolor => :red, :markersize => 2, :label => "",
                          :colorbar => true, :colorbar_title => colorbar_title,
                          :clims => clims),
        ([m1[end]], [m2[end]])))
    return nothing
end

# ---------------------------------------------------------------------------
# CrossSectionReport: schematic + ellipticity cartoon + printed property table
# ---------------------------------------------------------------------------

function _circle_coords(r::Real; n::Int = 181)
    t = range(0.0, 2π, length = n)
    return r .* cos.(t), r .* sin.(t)
end

# The true axis ratio is always ≈ 1 under the modeled near-circular-core
# regime (e² ≪ 1), so a to-scale ellipse would be visually indistinguishable
# from a circle: the deviation from circular (axis_ratio - 1) is amplified by
# `_ELLIPTICITY_EXAGGERATION`× area-preservingly (a·b stays 1) so the cartoon
# stays legible; the real ratio is annotated numerically. Only the tilt uses
# the actual axis angle un-scaled.
const _ELLIPTICITY_EXAGGERATION = 50

function _cartoon_ellipse(axis_angle::Real, axis_ratio::Real; n = 181)
    exaggerated_ratio = 1 + _ELLIPTICITY_EXAGGERATION * (axis_ratio - 1)
    a = sqrt(exaggerated_ratio)
    b = 1 / sqrt(exaggerated_ratio)
    t = range(0.0, 2π, length = n)
    cα = cos(axis_angle)
    sα = sin(axis_angle)
    x = a .* cos.(t)
    y = b .* sin.(t)
    return cα .* x .- sα .* y, sα .* x .+ cα .* y
end

_fmt_cutoff(λc) = _fmt(λc)
_fmt_cutoff(b::CutoffWavelengthBound) = string(b.relation, " ", _fmt(b.wavelength_m))

function _guided_mode_lines(r::CrossSectionReport)
    xs = r.cross_section
    header = something(xs.model_number, "Step-index cross section")
    cutoff = r.cutoff_wavelength_min_m == r.cutoff_wavelength_max_m ?
        _fmt_cutoff(r.cutoff_wavelength_min_m) * " m" :
        "[" * _fmt_cutoff(r.cutoff_wavelength_min_m) * ", " *
        _fmt_cutoff(r.cutoff_wavelength_max_m) * "] m"
    return [
        header,
        "λ = " * _fmt(r.λ_m) * " m,  T = " * _fmt(r.T_K) * " K",
        "n_phase_eff = " * _fmt(r.n_phase_eff),
        "n_group_eff = " * _fmt(r.n_group_eff),
        "n_phase_total = " * _fmt(r.n_phase_total),
        "n_group_total = " * _fmt(r.n_group_total),
        "V = " * _fmt(r.normalized_frequency),
        "NA = " * _fmt(r.numerical_aperture),
        "single mode: " * _fmt(r.is_single_mode),
        "λ_cutoff = " * cutoff,
    ]
end

function _dispersion_birefringence_lines(r::CrossSectionReport)
    xs = r.cross_section
    return [
        "D = " * _fmt(r.dispersion_parameter) * " s/m²",
        "β₂ = " * _fmt(r.group_velocity_dispersion_parameter) * " s²/m",
        "A_eff = " * _fmt(r.mode_area_eff_m2) * " m²",
        "Δβ (core ellipticity) = " *
            _fmt(r.birefringence_core_noncircularity_per_m) * " 1/m",
        "beat length = " * _fmt(r.beat_length_core_noncircularity_m) * " m",
        "axis ratio = " * _fmt(xs.ellipticity_axis_ratio),
        "axis angle = " * _fmt(xs.ellipticity_axis_angle) * " rad",
    ]
end

# Prints the numeric properties as a two-column table (guided mode |
# dispersion & birefringence). The cross-section header (model number) from
# `_guided_mode_lines` is the table title. Used by the recipe below to print
# alongside the graphics; core's generic `Base.show(io, ::MIME"text/plain",
# ::CrossSectionReport)` (`_bifrost_show_full`) governs plain REPL display.
function _print_cross_section_properties(io::IO, r::CrossSectionReport)
    left = _guided_mode_lines(r)
    right = _dispersion_birefringence_lines(r)
    title = left[1]
    body = left[2:end]
    colw = maximum(textwidth, body; init = 0) + 3
    println(io, title)
    println(io, rpad("Guided mode", colw), "Dispersion & birefringence")
    for i in 1:max(length(body), length(right))
        l = i <= length(body)  ? body[i]  : ""
        d = i <= length(right) ? right[i] : ""
        println(io, rpad(l, colw), d)
    end
    return nothing
end

@recipe function f(r::CrossSectionReport)
    xs = r.cross_section
    r_core_um = 0.5e6 * Float64(pmean(xs.core_diameter_m))
    r_clad_um = 0.5e6 * Float64(pmean(xs.cladding_diameter_m))
    r_Aeff_um = 1e6 * sqrt(Float64(pmean(r.mode_area_eff_m2)) / π)
    lim = 1.35 * max(r_clad_um, r_Aeff_um)

    # Numeric properties print as a two-column table; the figure is just the
    # two square graphical panels.
    _print_cross_section_properties(stdout, r)

    layout := (1, 2)
    legend --> false
    size --> (450, 225)

    # Panel 1: true-relative-scale core/cladding schematic. Both panels fix
    # equal-width, symmetric xlims/ylims alongside aspect_ratio = :equal so a
    # drawn circle renders as a circle rather than an ellipse. RecipesPipeline
    # tracks subplot attributes (title/aspect_ratio/framestyle/xlims/ylims)
    # per series rather than merging across a subplot's series, so every
    # `@series` targeting a given subplot restates the same values — omitting
    # them on a later series silently resets that subplot to its defaults.
    panel1_title = "Cross section"
    panel1_lims = (-lim, lim)
    @series begin
        subplot := 1
        seriestype := :shape
        fillcolor := :gray92
        linecolor := :gray40
        title := panel1_title
        titlefontsize := 9
        aspect_ratio := :equal
        framestyle := :axes
        xlims := panel1_lims
        ylims := panel1_lims
        _circle_coords(r_clad_um)
    end
    @series begin
        subplot := 1
        seriestype := :shape
        fillcolor := :steelblue
        fillalpha := 0.8
        linecolor := :gray20
        title := panel1_title
        titlefontsize := 9
        aspect_ratio := :equal
        framestyle := :axes
        xlims := panel1_lims
        ylims := panel1_lims
        _circle_coords(r_core_um)
    end
    @series begin
        subplot := 1
        seriestype := :path
        arrow := true
        linecolor := :black
        title := panel1_title
        titlefontsize := 9
        aspect_ratio := :equal
        framestyle := :axes
        xlims := panel1_lims
        ylims := panel1_lims
        annotations := [
            (0.75 * r_core_um, 0.28 * r_clad_um,
             (@sprintf("r_core = %.3g µm", r_core_um), 8, :left)),
            (-0.72 * r_clad_um, 0.80 * r_clad_um,
             (@sprintf("r_clad = %.3g µm", r_clad_um), 8, :left)),
        ]
        cs = cos(π / 4)
        [0.0, cs * r_core_um, NaN, 0.0, -cs * r_clad_um],
        [0.0, cs * r_core_um, NaN, 0.0, cs * r_clad_um]
    end
    # Effective mode-field radius, drawn as a dashed reference circle.
    @series begin
        subplot := 1
        seriestype := :path
        linestyle := :dash
        linewidth --> 1.5
        linecolor := :black
        title := panel1_title
        titlefontsize := 9
        aspect_ratio := :equal
        framestyle := :axes
        xlims := panel1_lims
        ylims := panel1_lims
        annotations := [
            (0.0, -r_Aeff_um - 0.12 * lim,
             (@sprintf("A_eff radius = %.3g µm", r_Aeff_um), 8, :center)),
        ]
        _circle_coords(r_Aeff_um)
    end

    # Panel 2: exaggerated ellipticity cartoon (numbers carry the truth).
    α = Float64(pmean(xs.ellipticity_axis_angle))
    axis_ratio = Float64(pmean(xs.ellipticity_axis_ratio))
    panel2_title = "Core ellipticity ($(_ELLIPTICITY_EXAGGERATION)× exaggerated)"
    panel2_lims = (-2.6, 2.6)
    @series begin
        subplot := 2
        seriestype := :path
        linestyle := :dash
        linecolor := :gray60
        title := panel2_title
        titlefontsize := 9
        aspect_ratio := :equal
        framestyle := :axes
        xlims := panel2_lims
        ylims := panel2_lims
        [-2.0, 2.0], [0.0, 0.0]
    end
    @series begin
        subplot := 2
        seriestype := :shape
        fillcolor := :steelblue
        fillalpha := 0.5
        linecolor := :gray20
        title := panel2_title
        titlefontsize := 9
        aspect_ratio := :equal
        framestyle := :axes
        xlims := panel2_lims
        ylims := panel2_lims
        _cartoon_ellipse(α, axis_ratio)
    end
    @series begin
        subplot := 2
        seriestype := :path
        linestyle := :dot
        linecolor := :black
        title := panel2_title
        titlefontsize := 9
        aspect_ratio := :equal
        framestyle := :axes
        xlims := panel2_lims
        ylims := panel2_lims
        annotations := [
            (0.0, -1.95, ("axis ratio = " * _fmt(xs.ellipticity_axis_ratio),
                          9, :center)),
            (0.0, -2.35, ("axis angle = " *
                          @sprintf("%.3g", xs.ellipticity_axis_angle * 180 / π) *
                          "° (" * @sprintf("%.3g", xs.ellipticity_axis_angle) * " rad)",
                          9, :center)),
        ]
        [-1.6 * cos(α), 1.6 * cos(α)], [-1.6 * sin(α), 1.6 * sin(α)]
    end
end

# ---------------------------------------------------------------------------
# Nonlinear spectra: NonlinearGainSpectrum / NonlinearIntensitySpectrum
# ---------------------------------------------------------------------------

# Offset-axis scale (Hz per display unit) and label, chosen by process. The
# Raman peak sits near 13.2 THz; the backward Brillouin shift near 11 GHz.
_offset_axis(kind::Symbol) =
    kind === :brillouin ? (1e9, "frequency shift [GHz]") :
                          (1e12, "frequency shift [THz]")

_kind_label(kind::Symbol) = kind === :brillouin ? "Brillouin" : "Raman"

# Series label: name the process, and the response model when one was chosen.
function _series_label(kind::Symbol, params::NamedTuple)
    model = get(params, :model, nothing)
    return isnothing(model) ? _kind_label(kind) : "$(_kind_label(kind)) ($model)"
end

# Symmetric ribbon (below, above) about the ensemble mean when values carry
# Particles; `nothing` for plain reals so no ribbon is drawn.
function _ensemble_ribbon(values, means)
    any(_mcm_is_particles, values) || return nothing
    lower = means .- _mcm_pmin.(values)
    upper = _mcm_pmax.(values) .- means
    return (lower, upper)
end

@recipe function f(spec::NonlinearGainSpectrum)
    scale, xlab = _offset_axis(spec.kind)
    x = spec.offset_Hz ./ scale
    y = _mcm_pmean.(spec.gain)
    xguide --> xlab
    yguide --> "modal gain [W⁻¹ m⁻¹]"
    title  --> "$(_kind_label(spec.kind)) gain (Stokes $(spec.direction))"
    label  --> _series_label(spec.kind, spec.params)
    band = _ensemble_ribbon(spec.gain, y)
    isnothing(band) || (ribbon --> band)
    return x, y
end

@recipe function f(spec::NonlinearIntensitySpectrum)
    scale, xlab = _offset_axis(spec.kind)
    x = spec.offset_Hz ./ scale
    y = _mcm_pmean.(spec.psd)
    xguide --> xlab
    yguide --> "noise PSD [dBc/Hz]"
    title  --> "$(_kind_label(spec.kind)) noise (Stokes $(spec.direction))"
    label  --> _series_label(spec.kind, spec.params)
    band = _ensemble_ribbon(spec.psd, y)
    isnothing(band) || (ribbon --> band)
    return x, y
end

# ---------------------------------------------------------------------------
# Path centerline: plot(fiber), plot(model), plot(path)
# ---------------------------------------------------------------------------
const _PATH_PARTICLES_MODES = (:mean, :swarm)

# Evenly-strided subset of 1:n (deduplicated, order-preserving), size <= k.
function _strided_indices(n::Int, k::Int)
    k <= 0 && return Int[]
    k >= n && return collect(1:n)
    return sort(unique(round.(Int, range(1, n; length = k))))
end

_built_path(p::Path) = p
_built_path(pb::PathBuilder) = build(pb)

function _built_path(f::Fiber)
    isnothing(f.path) && throw(ArgumentError(
        "cannot plot this Fiber: its `path` is `nothing` (the geometry was " *
        "stripped, e.g. inside a NonlinearIntensitySpectrum). Plot the built " *
        "path directly instead."))
    return f.path
end

# Resolve a path-bearing argument to (nominal_path, ensemble_paths). A built
# path can never itself carry `Particles` — geometry construction is
# scalar-only — so an uncertain `FiberModel` is the sole source of spread.
#
# Detecting that spread means reading `particle_count(model)`, not stored
# observables: a model is uncertainty-by-construction and has no observables
# to read. (`developing.md`'s "never introspect the fiber" rule governs
# *result* recipes, where the fiber is the wrong place to look.)
_path_realizations(arg, ::Symbol, ::Int) = (_built_path(arg), [])

function _path_realizations(model::FiberModel, particles::Symbol, max_paths::Int)
    nominal = _built_path(Fiber(_nominal_realization(model)))
    particles === :swarm || return (nominal, [])
    n = particle_count(model)
    n === nothing && return (nominal, [])
    return nominal, [_built_path(Fiber(scalarize(model, i)))
                     for i in _strided_indices(n, max_paths)]
end

# Bounding box over `paths` plus `diam`, the largest single-axis span. `diam`
# is the scale every length in the figure is expressed in — frame-triad arms
# and the padding around the box — so the rendering is invariant to the
# absolute size of the fiber.
function _path_box(paths)
    lo = fill(Inf, 3)
    hi = fill(-Inf, 3)
    for path in paths
        bb = bounding_box(path)
        lo = min.(lo, collect(Float64, bb.lo))
        hi = max.(hi, collect(Float64, bb.hi))
    end
    diam = maximum(hi .- lo)
    return lo, hi, (diam > 0 ? diam : 1.0)
end

# Extends `lo, hi` with the box already covered by series already drawn on
# the live plot (e.g. an earlier path from a previous `plot!` call in the
# same figure), read directly off each series' plotted x/y/z data. Recipe-
# private metadata (the `_bifrost_ellipse_trace` tag `_ellipse_trace_count`
# reads) does not survive here: Plots.jl consumes `extra_kwargs` to configure
# the 3D scene's `aspectratio` and clears it once rendered, so a tag stashed
# there is gone by the time a later `plot!` call inspects `:plot_object`.
# Falls back to the untouched box when there is no live plot (bare
# `RecipesBase.apply_recipe` in structural tests) or nothing drawn yet.
function _extend_box_from_plot(plotattributes, lo, hi)
    plt = get(plotattributes, :plot_object, nothing)
    plt === nothing && return lo, hi
    try
        for series in plt.series_list
            x = get(series.plotattributes, :x, nothing)
            y = get(series.plotattributes, :y, nothing)
            z = get(series.plotattributes, :z, nothing)
            (x isa AbstractVector && y isa AbstractVector &&
             z isa AbstractVector && !isempty(x)) || continue
            lo = min.(lo, (minimum(x), minimum(y), minimum(z)))
            hi = max.(hi, (maximum(x), maximum(y), maximum(z)))
        end
    catch
    end
    return lo, hi
end

# `Nickname` (or "") of the authored segment containing each arc length in
# `ss`, aligned element-for-element. Both `ss` and `intervals` are sorted
# ascending — true for `sample_path` output and for placed segments in build
# order — so one forward sweep suffices.
function _labels_at(intervals, ss)
    out = fill("", length(ss))
    n = length(intervals)
    n == 0 && return out
    j = 1
    for i in eachindex(ss)
        s = ss[i]
        while j < n && s >= intervals[j].s_hi
            j += 1
        end
        iv = intervals[j]
        if s >= iv.s_lo - 1e-9 && s <= iv.s_hi + 1e-9
            out[i] = iv.nickname
        end
    end
    return out
end

# Hover text for the rotator rows `cs` at one site.
function _rotator_label(path, cs)
    names = [segment_nickname(path.seg[c].segment) for c in cs]
    all(!isnothing, names) && return join(names, ", ")
    return length(cs) == 1 ? "rotator" : "$(length(cs)) rotators"
end

# A bare recipe carries its labels. A live renderer declares its hover support.
function _path_series!(plotattributes, arg;
                       supports_hover = !haskey(plotattributes, :plot_object) ||
                                        RecipesBase.is_key_supported(:hover))
    fidelity           = pop!(plotattributes, :fidelity, 1.0)
    s_window           = pop!(plotattributes, :s_range, nothing)
    segment_boundaries = pop!(plotattributes, :segment_boundaries, true)
    endpoints          = pop!(plotattributes, :endpoints, true)
    rotators           = pop!(plotattributes, :rotators, true)
    labels             = pop!(plotattributes, :labels, true)
    frame_at           = pop!(plotattributes, :frame_at, nothing)
    arc_length_color   = pop!(plotattributes, :arc_length_color, false)
    particles          = pop!(plotattributes, :particles, :mean)
    # Far smaller than the Poincaré cloud default: every realization here is a
    # full geometry build, not one more scatter point.
    max_cloud_points   = pop!(plotattributes, :max_cloud_points, 25)

    _check_particles(particles, _PATH_PARTICLES_MODES, "a path recipe")
    nominal, ensemble =
        _path_realizations(arg, particles, Int(max_cloud_points))

    s1, s2 = isnothing(s_window) ? (0.0, Float64(s_end(nominal))) :
             (Float64(s_window[1]), Float64(s_window[2]))
    lo, hi, = _path_box(vcat([nominal], ensemble))
    lo, hi = _extend_box_from_plot(plotattributes, lo, hi)
    diam = maximum(hi .- lo)
    diam = diam > 0 ? diam : 1.0

    # Plots.jl's `aspect_ratio = :equal` forces a literal 1:1:1 *pixel* cube on
    # a 3D Plotly scene whatever the data proportions, not the physically
    # true-to-scale rendering (one meter the same visual length on every axis)
    # a fiber centerline needs. True physical scaling is a Plotly `scene`
    # concept (`aspectmode`/`aspectratio`) with no cross-backend Plots.jl
    # attribute, so it goes through `extra_kwargs` — Plots.jl's documented
    # pass-through for backend-native options — mirroring what
    # `test/human/test_helper.jl`'s `_dark3d` does with raw PlotlyBase attrs.
    # This is the one attribute here that is not backend-agnostic: other 3D
    # backends ignore it and fall back to their own aspect handling.
    #
    # The padding is a uniform fraction of `diam` on every axis rather than a
    # fraction of each axis's own span, so a nearly-planar path still gets
    # visible clearance instead of a collapsed third axis.
    frame_arm = 0.20 * diam
    pad = isnothing(frame_at) ? 0.17 * diam : frame_arm + 0.02 * diam
    lo_p = lo .- pad
    hi_p = hi .+ pad
    span = hi_p .- lo_p
    longest = maximum(span)

    line_width = 4.0

    get!(plotattributes, :legend, false)
    get!(plotattributes, :xguide, "x (m)")
    get!(plotattributes, :yguide, "y (m)")
    get!(plotattributes, :zguide, "z (m)")
    get!(plotattributes, :xlims, (lo_p[1], hi_p[1]))
    get!(plotattributes, :ylims, (lo_p[2], hi_p[2]))
    get!(plotattributes, :zlims, (lo_p[3], hi_p[3]))
    get!(plotattributes, :extra_kwargs, Dict(:subplot => Dict(:scene => Dict(
        :aspectmode  => "manual",
        :aspectratio => Dict(:x => span[1] / longest, :y => span[2] / longest,
                             :z => span[3] / longest),
    ))))

    series_list = RecipesBase.RecipeData[]

    # Ensemble realizations first, so the nominal centerline draws over them.
    for epath in ensemble
        e = _expand(sample_path(epath, s1, s2; fidelity = fidelity))
        push!(series_list, _rd(plotattributes,
            Dict{Symbol,Any}(:primary => false, :seriestype => :path3d,
                             :linecolor => "#404040", :linealpha => 0.6,
                             :linewidth => 1, :label => ""),
            (e.x, e.y, e.z)))
    end

    e = _expand(sample_path(nominal, s1, s2; fidelity = fidelity))

    if segment_boundaries
        bnd = _collect_segment_boundaries(nominal, s1, s2)
        if !isempty(bnd.seg_bx)
            push!(series_list, _rd(plotattributes,
                Dict{Symbol,Any}(:primary => false, :seriestype => :scatter3d,
                                 :markercolor => :steelblue,
                                 :markerstrokewidth => 0,
                                 :markersize => 0.6 * line_width,
                                 :label => ""),
                (bnd.seg_bx, bnd.seg_by, bnd.seg_bz)))
        end
    end

    centerline = Dict{Symbol,Any}(:seriestype => :path3d,
                                  :linewidth => line_width, :label => "")
    if labels && supports_hover
        hover_labels = _labels_at(_segment_nickname_intervals(nominal), e.s)
        any(!isempty, hover_labels) && (centerline[:hover] = hover_labels)
    end
    if arc_length_color
        centerline[:line_z] = e.s
        centerline[:colorbar_title] = "arc length s (m)"
    else
        centerline[:linecolor] = get(plotattributes, :linecolor, :steelblue)
    end
    push!(series_list, _rd(plotattributes, centerline, (e.x, e.y, e.z)))

    # Draw the tangent over the centerline where both follow the same straight.
    if !isnothing(frame_at)
        for sf in frame_at
            fr = bishop_frame(nominal, Float64(sf))
            r = collect(Float64, fr.position)
            for (v, colour) in ((collect(Float64, fr.tangent),   :orange),
                                (collect(Float64, fr.bishop_e1), :steelblue),
                                (collect(Float64, fr.bishop_e2), :seagreen))
                tip = r .+ frame_arm .* v
                push!(series_list, _rd(plotattributes,
                    Dict{Symbol,Any}(:primary => false, :seriestype => :path3d,
                                     :linecolor => colour, :linewidth => line_width,
                                     :label => ""),
                    ([r[1], tip[1]], [r[2], tip[2]], [r[3], tip[3]])))
            end
        end
    end

    # One diamond per rotator site on the nominal path, drawn after the centerline and
    # the boundary dots that share its point. Hover names the site: its Nicknames when
    # every rotator there has one, else "rotator" / "n rotators".
    if rotators
        sites = [(u, cs) for (u, cs) in _rotator_sites(nominal) if s1 <= u <= s2]
        if !isempty(sites)
            pts = [collect(Float64, position(nominal, u)) for (u, _) in sites]
            marker = Dict{Symbol,Any}(:primary => false, :seriestype => :scatter3d,
                                      :markershape => :diamond, :markercolor => :darkorange,
                                      :markersize => 1.3 * line_width,
                                      :markerstrokewidth => 1, :markerstrokecolor => :black,
                                      :label => "")
            if supports_hover
                marker[:hover] = [_rotator_label(nominal, cs) for (_, cs) in sites]
            end
            push!(series_list, _rd(plotattributes, marker,
                ([q[1] for q in pts], [q[2] for q in pts], [q[3] for q in pts])))
        end
    end

    if endpoints
        marker = 0.9 * line_width
        for (idx, colour) in ((1, :green), (lastindex(e.x), :red))
            push!(series_list, _rd(plotattributes,
                Dict{Symbol,Any}(:primary => false, :seriestype => :scatter3d,
                                 :markercolor => colour, :markersize => marker,
                                 :markerstrokewidth => 1,
                                 :markerstrokecolor => :black, :label => ""),
                ([e.x[idx]], [e.y[idx]], [e.z[idx]])))
        end
    end

    return series_list
end

@recipe function f(f_::Fiber)
    append!(series_list, _path_series!(plotattributes, f_))
    nothing
end

@recipe function f(model::FiberModel)
    append!(series_list, _path_series!(plotattributes, model))
    nothing
end

@recipe function f(path::Path)
    append!(series_list, _path_series!(plotattributes, path))
    nothing
end

@recipe function f(spec::PathBuilder)
    append!(series_list, _path_series!(plotattributes, spec))
    nothing
end

end # module PlotsRecipesExt
