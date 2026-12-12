# Cross-section property report: a typed snapshot of the computed optical
# properties of a cross section at one wavelength and temperature. The struct
# is the dispatch target for the `RecipesBase` plotting extension
# (`ext/PlotsRecipesExt.jl`), which renders a schematic diagram, an ellipticity
# cartoon, and a property table from it.

"""
    CrossSectionReport

Eagerly computed optical properties of a [`StepIndexCrossSection`](@ref) at
vacuum wavelength `λ_m` (meters) and temperature `T_K` (kelvin), as
[`cross_section_report`](@ref) returns them.

Fields (SI units):

- `cross_section`: the reported cross section.
- `λ_m`, `T_K`: the evaluation point. `T_K` may carry MCM `Particles`.
- `n_phase_eff`, `n_group_eff`: effective phase and group indices of the LP₀₁ mode
  ([`n_phase_eff`](@ref), [`n_group_eff`](@ref)).
- `n_phase_total`, `n_group_total`: the same with the frozen draw-stress shift added
  ([`n_phase_total`](@ref), [`n_group_total`](@ref)).
- `normalized_frequency`: the V number.
- `numerical_aperture`: NA.
- `is_single_mode`: whether V is below the LP11 cutoff.
- `cutoff_wavelength_min_m`, `cutoff_wavelength_max_m`: LP11 cutoff wavelength
  (m) evaluated at the temperature-ensemble extremes (`cutoff_wavelength`
  requires a scalar temperature, so an uncertain `T_K` is bracketed with
  `_mcm_pmin`/`_mcm_pmax` rather than collapsed to its mean); the two coincide
  for a deterministic `T_K`. A cutoff outside the wavelength window of the core glass
  is a [`CutoffWavelengthBound`](@ref) at the edge of that window instead of a number,
  and the printed report says it lies below or above that edge.
- `dispersion_parameter`: chromatic dispersion D (s/m²).
- `group_velocity_dispersion_parameter`: β₂ (s²/m).
- `mode_area_eff_m2`: effective mode area (m²; [`mode_area_eff`](@ref)).
- `birefringence_core_noncircularity_per_m`: signed Δβ (1/m) from the stored
  ellipticity axis ratio.
- `beat_length_core_noncircularity_m`: `2π / |Δβ|` (m; `Inf` for a circular
  core).

Numeric properties lift through MCM `Particles` when `T_K` does.
"""
struct CrossSectionReport{TL<:Real,TT<:Real,T<:Real}
    cross_section::StepIndexCrossSection
    λ_m::TL
    T_K::TT
    n_phase_eff::T
    n_group_eff::T
    n_phase_total::T
    n_group_total::T
    normalized_frequency::T
    numerical_aperture::T
    is_single_mode::Bool
    cutoff_wavelength_min_m::Union{Float64,CutoffWavelengthBound}
    cutoff_wavelength_max_m::Union{Float64,CutoffWavelengthBound}
    dispersion_parameter::T
    group_velocity_dispersion_parameter::T
    mode_area_eff_m2::T
    birefringence_core_noncircularity_per_m::T
    beat_length_core_noncircularity_m::T
end

"""
    cross_section_report(xs::StepIndexCrossSection; λ_m = 1550e-9, T_K = 297.15)

Compute the optical properties of `xs` at vacuum wavelength `λ_m`, in meters, and
temperature `T_K`, in kelvin, and return them as a [`CrossSectionReport`](@ref). `T_K` may
carry MCM `Particles`. The LP11 cutoff is searched for within the wavelength window of the
core glass, and a cutoff outside that window is returned as a
[`CutoffWavelengthBound`](@ref). A `λ_m` or `T_K` outside the window of a glass throws an
`ArgumentError`, and a fluorine-doped cladding throws an
[`UnsupportedPropertyError`](@ref Bifrost.Utils.UnsupportedPropertyError).
"""
function cross_section_report(
    xs::StepIndexCrossSection;
    λ_m::Real = 1550e-9,
    T_K::Real = FIBER_T_REF_K_DEFAULT,
)
    n_ph_eff = n_phase_eff(xs, λ_m, T_K)
    n_g_eff = n_group_eff(xs, λ_m, T_K)
    n_ph_total = n_phase_total(xs, λ_m, T_K)
    n_g_total = n_group_total(xs, λ_m, T_K)
    V = normalized_frequency(xs, λ_m, T_K)
    NA = numerical_aperture(xs, λ_m, T_K)
    single_mode = is_single_mode(xs, λ_m, T_K)
    λc_a = _cutoff_wavelength_or_bound(xs, _mcm_pmin(T_K))
    λc_b = _cutoff_wavelength_or_bound(xs, _mcm_pmax(T_K))
    λc_min, λc_max = _cutoff_wavelength_extremes(λc_a, λc_b)
    D = dispersion_parameter(xs, λ_m, T_K)
    β₂ = group_velocity_dispersion_parameter(xs, λ_m, T_K)
    A_eff = mode_area_eff(xs, λ_m, T_K)
    Δβ = birefringence_core_noncircularity(xs, λ_m, T_K)
    L_beat = 2π / abs(Δβ)
    props = promote(n_ph_eff, n_g_eff, n_ph_total, n_g_total, V, NA, D, β₂, A_eff, Δβ,
                    L_beat)
    return CrossSectionReport(
        xs, λ_m, T_K,
        props[1], props[2], props[3], props[4], props[5], props[6],
        single_mode, λc_min, λc_max,
        props[7], props[8], props[9], props[10], props[11],
    )
end

# The lesser and the greater of two cutoffs, each a wavelength or a bound. A bound below
# the window precedes every wavelength inside it, and a bound above follows them.
_cutoff_rank(λc::Real) = (0, λc)
_cutoff_rank(b::CutoffWavelengthBound) = (b.relation === :below ? -1 : 1, b.wavelength_m)
_cutoff_wavelength_extremes(λc_a, λc_b) =
    _cutoff_rank(λc_a) <= _cutoff_rank(λc_b) ? (λc_a, λc_b) : (λc_b, λc_a)

_cutoff_wavelength_row(λc::Real) = _bifrost_round(λc)
_cutoff_wavelength_row(b::CutoffWavelengthBound) =
    string(b.relation, " ", _bifrost_round(b.wavelength_m),
           ", outside the wavelength window of the core glass")

function Base.show(io::IO, r::CrossSectionReport)
    _bifrost_show_compact(io, "CrossSectionReport",
        (_cross_section_label(r.cross_section),
         string("λ=", _bifrost_round(r.λ_m), " m"),
         string("T=", _bifrost_round(r.T_K), " K")))
end

function Base.show(io::IO, ::MIME"text/plain", r::CrossSectionReport)
    rows = (
        ("cross_section", sprint(show, r.cross_section)),
        ("λ_m", _bifrost_round(r.λ_m)),
        ("T_K", _bifrost_round(r.T_K)),
        ("n_phase_eff", _bifrost_round(r.n_phase_eff)),
        ("n_group_eff", _bifrost_round(r.n_group_eff)),
        ("n_phase_total", _bifrost_round(r.n_phase_total)),
        ("n_group_total", _bifrost_round(r.n_group_total)),
        ("normalized_frequency", _bifrost_round(r.normalized_frequency)),
        ("numerical_aperture", _bifrost_round(r.numerical_aperture)),
        ("is_single_mode", r.is_single_mode),
        ("cutoff_wavelength_min_m", _cutoff_wavelength_row(r.cutoff_wavelength_min_m)),
        ("cutoff_wavelength_max_m", _cutoff_wavelength_row(r.cutoff_wavelength_max_m)),
        ("dispersion_parameter", _bifrost_round(r.dispersion_parameter)),
        ("group_velocity_dispersion_parameter",
            _bifrost_round(r.group_velocity_dispersion_parameter)),
        ("mode_area_eff_m2", _bifrost_round(r.mode_area_eff_m2)),
        ("birefringence_core_noncircularity_per_m",
            _bifrost_round(r.birefringence_core_noncircularity_per_m)),
        ("beat_length_core_noncircularity_m",
            _bifrost_round(r.beat_length_core_noncircularity_m)),
    )
    _bifrost_show_full(io, "CrossSectionReport", rows)
end
