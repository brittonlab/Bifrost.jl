"""
Backward stimulated-Brillouin gain for a step-index SiO₂–GeO₂ fibre.

Only backward (counter-propagating) SBS is modelled; forward Brillouin (GAWBS)
is ~30 dB weaker and omitted. The gain spectrum is Lorentzian, peaked at the
backward Bragg shift `ν_B` from [`brillouin_freq_shift`](@ref) with the FWHM from
the material [`brillouin_linewidth`](@ref).

The peak gain follows the material electrostrictive expression in
[`brillouin_gain_peak`](@ref). `linewidth_Hz` overrides the material gain FWHM
from [`brillouin_linewidth`](@ref) (25 MHz by default), setting both peak strength
and spectral width. Optical–acoustic mode overlap is not modelled. The gain is that of a
Stokes wave aligned with the pump; [`nl_gain_matrix`](@ref) gives its dependence on
the Stokes polarization.
"""

# Backward SBS is only modelled for SilicaGermaniaGlass fibres, whose bulk
# acoustic properties the material layer provides.
function _require_brillouin_material(cs::FiberCrossSection)
    (cs.core_material isa SilicaGermaniaGlass &&
     cs.cladding_material isa SilicaGermaniaGlass) || throw(UnsupportedPropertyError(
        "brillouin", "$(nameof(typeof(cs.core_material))) core / " *
        "$(nameof(typeof(cs.cladding_material))) cladding cross section"))
    return nothing
end

"""
    brillouin_gain_lorentzian(Ω, Ω_B, g_peak, Δν_FWHM) -> m/W

Lorentzian Brillouin gain spectrum `g_peak·(Γ/2)² / ((Ω−Ω_B)² + (Γ/2)²)`, peaked
at `Ω_B = 2π·ν_B` with FWHM `Δν_FWHM` (Hz). `Ω` is the angular-frequency offset
(rad/s).
"""
function brillouin_gain_lorentzian(Ω, Ω_B, g_peak, Δν_FWHM)
    hwhm = π * Δν_FWHM      # Γ/2 = π·Δν_FWHM
    return g_peak * hwhm^2 / ((Ω - Ω_B)^2 + hwhm^2)
end

"""
    nl_gain(:brillouin, cs, f, Δf, dir; T_K=297.15, linewidth_Hz=nothing) -> W⁻¹m⁻¹

Backward stimulated-Brillouin modal gain coefficient at pump optical frequency
`f` (Hz) and frequency offset `Δf` (Hz): the Lorentzian material gain
[`brillouin_gain_lorentzian`](@ref), peaked at the Bragg shift
[`brillouin_freq_shift`](@ref), divided by the effective mode area. Only backward
SBS is modelled — `dir` must be `:back` (`:forward` throws
`UnsupportedPropertyError`) and the core/cladding must be `SilicaGermaniaGlass`.
`linewidth_Hz` supplies a gain FWHM in Hz for both peak strength and spectral
width; `nothing` uses the material default (25 MHz). Uncertain `T_K` lifts
through `Particles`. The gain and linewidth of silica follow [bibkey:kobyakov2010a](@cite),
and the Bragg shift and its trend with doping follow [bibkey:nikles1997a](@cite).
"""
function nl_gain(::Val{:brillouin}, cs::FiberCrossSection, f, Δf, dir;
                 T_K = FIBER_T_REF_K_DEFAULT, linewidth_Hz = nothing)
    _check_nl_direction(dir)
    _nonlinear_cross_section(cs)
    _require_brillouin_material(cs)
    dir === :back || throw(UnsupportedPropertyError(
        "brillouin", "forward direction (only backward SBS is modelled)"))
    λ_pump = u.c / f
    Ω_B    = 2π * brillouin_freq_shift(cs, λ_pump, T_K)
    Δν = isnothing(linewidth_Hz) ? brillouin_linewidth(cs.core_material, T_K) : linewidth_Hz
    g_peak = brillouin_gain_peak(cs.core_material, λ_pump, T_K; linewidth_Hz = Δν)
    g_mat  = brillouin_gain_lorentzian(2π * Δf, Ω_B, g_peak, Δν)
    return g_mat / mode_area_eff(cs, λ_pump, T_K)
end

# ── Polarization-resolved backward Brillouin gain ──────────────────────────
#
# In ordinary weakly guiding single-mode silica the backward Stokes wave couples to the
# pump through one quasi-longitudinal acoustic mode. Electrostriction drives that mode
# with the product of pump and Stokes fields, and the mode scatters the pump back into
# the Stokes field, so in shared real transverse axes the gain operator on the Stokes
# field is
#
#     K_B = g_B·ρ,
#
# with ρ the unit-trace pump coherency and g_B the modal gain `nl_gain` returns, read as
# the gain of a Stokes wave locally aligned with the pump (bibkey:zadok2008a, Eq. 3a). The
# Stokes state orthogonal to the pump has no gain. Shear and higher-order acoustic modes,
# and the overlap that would weight them, are outside this approximation.

_nl_gain_coefficients(::Val{:brillouin}, cs, f, Δf, dir; T_K, linewidth_Hz = nothing) =
    _brillouin_structure(nl_gain(Val(:brillouin), cs, f, Δf, dir; T_K, linewidth_Hz))

# The source carries the thermal occupancy of the acoustic mode itself, n_th(ν_B) + 1, at
# every offset of its line: the line is one damped mode. The occupancy at the optical
# offset instead would diverge in the Lorentzian's tail as the offset reaches the pump.
function _nl_source_coefficients(::Val{:brillouin}, cs, f, Δf, dir; T_K,
                                 linewidth_Hz = nothing)
    g = nl_gain(Val(:brillouin), cs, f, Δf, dir; T_K, linewidth_Hz)
    νB = brillouin_freq_shift(cs, u.c / f, T_K)
    return _brillouin_structure(g * (thermal_phonon_number(2π * νB, T_K) + 1))
end

_brillouin_structure(g) = (I = zero(g), rho = g, rhoT = zero(g))

# The Stokes line's centre and half width at half maximum (Hz), nominal values when the
# temperature is uncertain, for resolving it inside a receiver channel.
function _nl_spectral_line(::Val{:brillouin}, cs, f, dir; T_K, linewidth_Hz = nothing)
    νB = brillouin_freq_shift(cs, u.c / f, T_K)
    Δν = isnothing(linewidth_Hz) ? brillouin_linewidth(cs.core_material, T_K) : linewidth_Hz
    return (center = _mcm_pmean(νB), hwhm = _mcm_pmean(Δν) / 2)
end

"""
    nl_intensity(:brillouin, fiber, f, Δf, dir, s, I; T_K=fiber.T_ref_K,
                 quantized=true, α=nothing, α_signal=nothing, channel=nothing,
                 linewidth_Hz=nothing) -> dBc/Hz

Single-sided backward spontaneous-Brillouin noise PSD at the launch end, relative to the
pump carrier, at offset `Δf` (Hz), for light scattered along `s` meters by a pump of
intensity `I` (W/m²). Only backward SBS is modelled (`dir` must be `:back`). The noise
grows with the backward collection length of [`nl_intensity`](@ref) for `:raman`, with
the pump attenuating at `α` and the scattered light at `α_signal`, which default as they
do there. `linewidth_Hz` supplies the gain FWHM in Hz for both peak and width; `nothing`
uses the material default (25 MHz). Uncertain `T_K` lifts through `Particles`.
"""
function nl_intensity(::Val{:brillouin}, fiber::Fiber, f, Δf, dir, s, I;
                      T_K = fiber.T_ref_K, quantized::Bool = true,
                      α = nothing, α_signal = nothing, channel = nothing,
                      linewidth_Hz = nothing)
    _check_nl_direction(dir)
    cs = _nonlinear_cross_section(fiber)
    _require_brillouin_material(cs)
    λ  = u.c / f
    α_p = isnothing(α) ? smf28_attenuation(λ) : α
    L_rx(δf) = _receiver_length(:back, s, α_p, _scattered_attenuation(α, α_signal, f - δf))
    P_pump = I * mode_area_eff(cs, λ, T_K)
    ratio_at(δf) = _nl_noise_ratio(
        nl_gain(Val(:brillouin), cs, f, δf, dir;
                T_K = T_K, linewidth_Hz = linewidth_Hz),
        f, δf, T_K, L_rx(δf), _loss_length(s, α_p), P_pump;
        quantized = quantized, pump_depletion = false)
    isnothing(channel) || return _nl_channel_integral(ratio_at, channel[1], channel[2])
    return 10 * log10(ratio_at(Δf))
end

"""
    brillouin_threshold(fiber, f, s; T_K=fiber.T_ref_K, α=nothing,
                        linewidth_Hz=nothing) -> W

Estimate the launched power (W) for backward SBS with a narrowband continuous-wave
pump using the conventional peak gain exponent of 21
[bibkey:smith1972a](@cite).
The estimate is ``21/(g_{B,\\mathrm{peak}} L_p)``, where the peak modal gain is in
W⁻¹m⁻¹ and ``L_p`` integrates the relative pump power over `s` meters. The pump
power attenuation `α` (1/m) defaults to the SMF-28 value at pump frequency `f` (Hz).
The core and cladding must be `SilicaGermaniaGlass`. `linewidth_Hz` sets the gain
FWHM in Hz and defaults to the material linewidth (25 MHz).
"""
function brillouin_threshold(fiber::Fiber, f, s;
                             T_K = fiber.T_ref_K, α = nothing, linewidth_Hz = nothing)
    G_th = 21.0    # Smith (1972) SBS threshold gain parameter
    cs = _nonlinear_cross_section(fiber)
    _require_brillouin_material(cs)
    λ  = u.c / f
    α_use  = isnothing(α) ? smf28_attenuation(λ) : α
    νB     = brillouin_freq_shift(cs, λ, T_K)
    g_peak = nl_gain(Val(:brillouin), cs, f, νB, :back;
                     T_K = T_K, linewidth_Hz = linewidth_Hz)
    return G_th / (g_peak * _effective_length_forward(s, α_use))
end
