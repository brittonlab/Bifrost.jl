"""
Stimulated-Raman gain of fused silica, with four interchangeable response
models selected by a [`RamanResponseModel`](@ref) singleton (or the symbols
`:bw` / `:tabulated` / `:hc` / `:la`):

  - [`BlowWood`](@ref) — two-parameter damped-oscillator model. Closed form and
    fast; good near the 13 THz peak, overestimates the tail beyond ~20 THz.
  - [`Tabulated`](@ref) — Lin & Agrawal (2006) 50-point measured spectrum,
    Kramers-Kronig-normalised and cubic-spline interpolated. Accurate to 25 THz.
  - [`HollenbeckCantrell`](@ref) — 13-mode Gaussian-damped oscillator model;
    captures the 15.2 THz shoulder. Precomputed at load via a sine transform.
  - [`LinAgrawal`](@ref) — isotropic and anisotropic damped responses; the only
    model with a cross-polarized gain, fitted over 0–15 THz.

The imaginary response `Im[h̃_R(Ω)]` is antisymmetric in the angular offset `Ω`;
the modal gain is `g_R(Ω) = 2·γ·f_R·Im[h̃_R(Ω)]`, in W⁻¹m⁻¹, with `f_R` the
fractional Raman contribution and `γ` the fibre nonlinear coefficient. There is
no module-level default model — pick one explicitly at each call site.
"""

# ── Silica Raman constants ──────────────────────────────────────────────────
"Fractional Raman contribution `f_R` of fused silica (dimensionless)."
const RAMAN_FRACTION = 0.18
"Angular frequency of the dominant silica Raman peak (rad/s, 13.2 THz)."
const RAMAN_PEAK_OMEGA = 2π * 13.2e12
"Smith (1972) stimulated-Raman threshold gain parameter G_th ≈ 16."
const RAMAN_THRESHOLD_G = 16.0

const _RAMAN_TAU1 = 12.2e-15          # Blow-Wood time constant τ₁ (s)
const _RAMAN_TAU2 = 32.0e-15          # Blow-Wood time constant τ₂ (s)
const _RAMAN_C_CM = u.c * 100         # speed of light in cm/s (HC modes use cm⁻¹)

# ── Response-model singletons and configuration ─────────────────────────────
"""
    abstract type RamanResponseModel

Tag type selecting the silica Raman response model. Concrete subtypes
[`BlowWood`](@ref), [`Tabulated`](@ref), and [`HollenbeckCantrell`](@ref)
dispatch [`im_h_R`](@ref) and `_g_R` at the type level.
"""
abstract type RamanResponseModel end

"Two-parameter damped-oscillator model of [bibkey:blow1989a](@cite)."
struct BlowWood <: RamanResponseModel end
"50-point spectrum tabulated in [bibkey:lin2006a](@cite), cubic-spline interpolated."
struct Tabulated <: RamanResponseModel end
"13-mode Gaussian-damped oscillator model of [bibkey:hollenbeck2002a](@cite)."
struct HollenbeckCantrell <: RamanResponseModel end
"""
    LinAgrawal()

Raman response of [bibkey:lin2006a](@cite) with isotropic and anisotropic parts, the only
model that resolves polarization. Its scalar gain is the copolarized gain, Eq. 4 of that
work, and it pairs with [`RAMAN_FRACTION_LIN_AGRAWAL`](@ref). Offsets must lie within
±15 THz, the range over which the work fits both the copolarized and the cross-polarized
gain.
"""
struct LinAgrawal <: RamanResponseModel end

const _RAMAN_MODEL_FROM_SYMBOL = Dict{Symbol,RamanResponseModel}(
    :bw => BlowWood(), :tabulated => Tabulated(), :hc => HollenbeckCantrell(),
    :la => LinAgrawal())

"""
    RAMAN_FRACTION_LIN_AGRAWAL

Fractional Raman contribution `f_R = 0.245` of [`LinAgrawal`](@ref), the value that work
pairs with its response function ([bibkey:lin2006a](@cite)).
"""
const RAMAN_FRACTION_LIN_AGRAWAL = 0.245

# The fraction each model is calibrated with: Agrawal's 0.18 for the single-band models.
_raman_fraction(::RamanResponseModel) = RAMAN_FRACTION
_raman_fraction(::LinAgrawal) = RAMAN_FRACTION_LIN_AGRAWAL

_raman_model(m::RamanResponseModel) = m
_raman_model(m::AbstractString) = _raman_model(Symbol(m))
_raman_model(m::Symbol) =
    get(_RAMAN_MODEL_FROM_SYMBOL, m) do
        throw(ArgumentError("Raman model must be one of " *
            "$(sort(collect(keys(_RAMAN_MODEL_FROM_SYMBOL)))) or a " *
            "RamanResponseModel; got $(repr(m))"))
    end

function _raman_offset_range(model, limit_THz)
    Ωmax = 2π * (limit_THz * 1e12)
    return ValidRange(-Ωmax, Ωmax, "$model Raman offset Ω (rad/s, |Δf| ≤ $limit_THz THz)")
end

"""
    RamanConfig(; model=BlowWood(), fR=nothing)
    RamanConfig(model, fR=nothing)

Choose the silica Raman response model and its Raman fraction `fR ∈ [0, 1]`.
The model may be a singleton, a symbol (`:bw`, `:tabulated`, `:hc`, or `:la`), or the
corresponding string. By default, use [`RAMAN_FRACTION_LIN_AGRAWAL`](@ref) for
[`LinAgrawal`](@ref) and [`RAMAN_FRACTION`](@ref) for the other models.
"""
struct RamanConfig{M<:RamanResponseModel}
    model::M
    fR::Float64
    function RamanConfig{M}(model::M, fR::Real) where {M<:RamanResponseModel}
        0 ≤ fR ≤ 1 || throw(ArgumentError("fR must be in [0, 1]; got $fR"))
        return new(model, float(fR))
    end
end
RamanConfig(model::M, fR::Union{Nothing,Real} = nothing) where {M<:RamanResponseModel} =
    RamanConfig{M}(model, something(fR, _raman_fraction(model)))
RamanConfig(model::Union{Symbol,AbstractString}, fR::Union{Nothing,Real} = nothing) =
    RamanConfig(_raman_model(model), fR)
RamanConfig(; model = BlowWood(), fR::Union{Nothing,Real} = nothing) =
    RamanConfig(_raman_model(model), fR)

# ── Blow-Wood analytic response ─────────────────────────────────────────────
"Complex Blow-Wood frequency response `h̃_R(Ω)` (analytic Fourier transform)."
function _raman_response_freq_bw(Ω)
    τ1, τ2 = _RAMAN_TAU1, _RAMAN_TAU2
    num = (τ1^2 + τ2^2) / (τ1^2 * τ2^2)
    den = (1 / τ2 - im * Ω)^2 + (1 / τ1)^2
    return num / den
end

# ── Hollenbeck-Cantrell 13-mode response (precomputed at load) ───────────────
const _HC_NU_CM = [56.25, 100.00, 231.25, 362.50, 463.00, 497.00, 611.50,
                   691.67, 793.67, 835.50, 930.00, 1080.00, 1215.00]
const _HC_AMP = [1.00, 11.40, 36.67, 67.67, 74.00, 4.50, 6.80,
                 4.60, 4.20, 4.50, 2.70, 3.10, 3.00]
const _HC_GAUSS_FWHM_CM = [52.10, 110.42, 175.00, 162.50, 135.33, 24.50, 41.50,
                           155.00, 59.50, 64.30, 150.00, 91.00, 160.00]
const _HC_LORENTZ_FWHM_CM = [17.37, 38.81, 58.33, 54.17, 45.11, 8.17, 13.83,
                             51.67, 19.83, 21.43, 50.00, 30.33, 53.33]

const _HC_OMEGA_V = 2π .* _RAMAN_C_CM .* _HC_NU_CM
const _HC_GAUSS = π .* _RAMAN_C_CM .* _HC_GAUSS_FWHM_CM
const _HC_LORENTZ = π .* _RAMAN_C_CM .* _HC_LORENTZ_FWHM_CM

function _hc_response_time_unnorm(t::AbstractVector)
    h = zeros(Float64, length(t))
    @inbounds for k in eachindex(t)
        tk = float(t[k])
        tk > 0 || continue
        acc = 0.0
        for i in eachindex(_HC_AMP)
            acc += _HC_AMP[i] * exp(-_HC_LORENTZ[i] * tk) *
                   exp(-_HC_GAUSS[i]^2 * tk^2 / 4) * sin(_HC_OMEGA_V[i] * tk)
        end
        h[k] = acc
    end
    return h
end

const _HC_OFFSET_RANGE = _raman_offset_range(:hc, 40.0)
const _hc_time_grid = collect(range(0.0; step = 0.5e-15, length = Int(round(3.0e-12 / 0.5e-15))))
const _hc_response_norm =
    _hc_response_time_unnorm(_hc_time_grid) ./ _trapz(_hc_response_time_unnorm(_hc_time_grid), _hc_time_grid)
const _hc_omega_grid = collect(range(0.0, _HC_OFFSET_RANGE.hi; length = 801))
const _hc_im_response = let
    out = zeros(Float64, length(_hc_omega_grid))
    @inbounds for k in eachindex(_hc_omega_grid)
        ω = _hc_omega_grid[k]
        out[k] = _trapz(_hc_response_norm .* sin.(ω .* _hc_time_grid), _hc_time_grid)
    end
    out
end
const _HC_SPLINE = DataInterpolations.CubicSpline(_hc_im_response, _hc_omega_grid)

function _im_h_R_hc(Ω)
    a = abs(_check_range(Ω, _HC_OFFSET_RANGE))
    val = max(_HC_SPLINE(a), 0.0)
    isfinite(val) || (val = 0.0)
    return Ω >= 0 ? val : -val
end

# ── Lin-Agrawal tabulated response (precomputed at load) ─────────────────────
const _TAB_FREQ_THZ = [
    0.00, 0.50, 1.00, 1.50, 2.00, 2.50, 3.00, 3.50, 4.00, 4.50, 5.00, 5.50,
    6.00, 6.50, 7.00, 7.50, 8.00, 8.50, 9.00, 9.50, 10.00, 10.50, 11.00, 11.50,
    12.00, 12.50, 13.00, 13.20, 13.50, 14.00, 14.50, 15.00, 15.20, 15.50, 16.00,
    16.50, 17.00, 17.50, 18.00, 18.50, 19.00, 19.50, 20.00, 21.00, 22.00, 23.00,
    24.00, 25.00, 27.00, 30.00]
const _TAB_IM_RAW = [
    0.000, 0.005, 0.015, 0.032, 0.055, 0.080, 0.105, 0.138, 0.175, 0.215, 0.260,
    0.305, 0.355, 0.405, 0.455, 0.508, 0.562, 0.617, 0.672, 0.724, 0.772, 0.818,
    0.858, 0.893, 0.926, 0.960, 0.988, 1.000, 0.990, 0.962, 0.928, 0.895, 0.900,
    0.888, 0.850, 0.790, 0.710, 0.610, 0.495, 0.380, 0.275, 0.185, 0.118, 0.042,
    0.013, 0.004, 0.001, 0.000, 0.000, 0.000]
@assert length(_TAB_FREQ_THZ) == length(_TAB_IM_RAW) "tabulated Raman length mismatch"

const _TAB_OMEGA = _TAB_FREQ_THZ .* 1e12 .* 2π
const _TAB_OFFSET_RANGE = _raman_offset_range(:tabulated, last(_TAB_FREQ_THZ))
# Kramers-Kronig normalisation so Re[h̃_R(0)] = 1: 1 = (2/π)∫ Im[h̃_R(Ω)]/Ω dΩ.
const _tab_im_norm = let
    mask = _TAB_OMEGA .> 0
    scale = 1.0 / ((2 / π) * _simpson(_TAB_IM_RAW[mask] ./ _TAB_OMEGA[mask], _TAB_OMEGA[mask]))
    _TAB_IM_RAW .* scale
end
const _TAB_SPLINE = DataInterpolations.CubicSpline(_tab_im_norm, _TAB_OMEGA)

function _im_h_R_tabulated(Ω)
    a = abs(_check_range(Ω, _TAB_OFFSET_RANGE))
    a == 0 && return zero(float(Ω))
    val = max(_TAB_SPLINE(a), 0.0)
    isfinite(val) || return zero(float(Ω))
    return Ω >= 0 ? val : -val
end

# ── Lin-Agrawal isotropic and anisotropic response ─────────────────────────
# bibkey:lin2006a, Eqs. 1–4: R_a = f_a·h_a and R_b = f_b·h_b + f_c·h_a, with h_a the
# Blow-Wood oscillator above (Eq. 2, the same τ₁ and τ₂) and
# h_b(τ) = (2τ_b − τ)/τ_b² · exp(−τ/τ_b) (Eq. 3). Both kernels integrate to one, and
# both transform with e^{+iΩτ} like the other models here.
const _LA_TAU_B = 96.0e-15
const _LA_FA = 0.75
const _LA_FB = 0.21
const _LA_FC = 0.04
const _LA_OFFSET_RANGE = _raman_offset_range(:la, 15)

# Im h̃_a(Ω)/Ω and Im h̃_b(Ω)/Ω, even in Ω and finite at Ω = 0, in seconds. With
# c = τ₁⁻² + τ₂⁻², h̃_a = c/(c − Ω² − 2iΩ/τ₂); with x = Ωτ_b, h̃_b = (1 − 2ix)/(1 − ix)².
function _la_im_kernels_per_Ω(Ω)
    τ1, τ2, τb = _RAMAN_TAU1, _RAMAN_TAU2, _LA_TAU_B
    c = 1 / τ1^2 + 1 / τ2^2
    ha = 2c / (τ2 * ((c - Ω^2)^2 + (2Ω / τ2)^2))
    x = Ω * τb
    hb = 2τb * x^2 / (1 + x^2)^2
    return ha, hb
end

# Im R̃_a(Ω)/Ω and Im R̃_b(Ω)/Ω, in seconds, within the fitted offset range.
function _la_im_parts_per_Ω(Ω)
    _check_range(Ω, _LA_OFFSET_RANGE)
    ha, hb = _la_im_kernels_per_Ω(Ω)
    return (a = _LA_FA * ha, b = _LA_FB * hb + _LA_FC * ha)
end

# ── Dispatched response and gain ────────────────────────────────────────────
"""
    im_h_R(model::RamanResponseModel, Ω) -> Real

Imaginary part of the silica Raman frequency response `Im[h̃_R(Ω)]`,
antisymmetric in the angular-frequency offset `Ω` (rad/s). For [`LinAgrawal`](@ref),
return the copolarized response `Im[R̃_a(Ω) + R̃_b(Ω)]`. The absolute offset `|Ω| / (2π)`
may reach 15 THz for `LinAgrawal`, 30 THz for `Tabulated`, and 40 THz for
`HollenbeckCantrell`. An offset outside the selected range throws an `ArgumentError`,
including when a receiver channel extends beyond either limit.
"""
im_h_R(::BlowWood, Ω) = imag(_raman_response_freq_bw(Ω))
im_h_R(::Tabulated, Ω) = _im_h_R_tabulated(Ω)
im_h_R(::HollenbeckCantrell, Ω) = _im_h_R_hc(Ω)
im_h_R(::LinAgrawal, Ω) = (p = _la_im_parts_per_Ω(Ω); Ω * (p.a + p.b))

"""
    _g_R(model::RamanResponseModel, Ω, γ; fR=nothing) -> W⁻¹m⁻¹
    _g_R(Ω, γ; config=RamanConfig()) -> W⁻¹m⁻¹

Raman modal gain coefficient `2·γ·f_R·Im[h̃_R(Ω)]`. `Ω` is the angular-frequency
shift from the pump (rad/s), `γ` the fibre nonlinear coefficient (W⁻¹m⁻¹). Stokes
(`Ω > 0`) gives positive gain; anti-Stokes (`Ω < 0`) negative.

The gain is on an absolute scale: `Im[h̃_R]` is Kramers-Kronig-normalised to
`Re[h̃_R(0)] = 1`, and `fR ∈ [0, 1]` is the physical fractional Raman contribution
to the Kerr response, not a free scaling factor. `fR = nothing` takes the model's own
fraction (`RAMAN_FRACTION = 0.18` for the single-band models, Agrawal NLFO 6e;
[`RAMAN_FRACTION_LIN_AGRAWAL`](@ref) for [`LinAgrawal`](@ref)).
"""
_g_R(model::RamanResponseModel, Ω, γ; fR::Union{Nothing,Real} = nothing) =
    2 * γ * something(fR, _raman_fraction(model)) * im_h_R(model, Ω)
_g_R(Ω, γ; config::RamanConfig = RamanConfig()) = _g_R(config.model, Ω, γ; fR = config.fR)

"""
    nl_gain(:raman, cs, f, Δf, dir; T_K=297.15, model=:bw, fR=nothing) -> W⁻¹m⁻¹

Stimulated-Raman modal gain coefficient at pump optical frequency `f` (Hz) and
frequency offset `Δf` (Hz, positive = Stokes): `2·γ·f_R·Im[h̃_R(2π·Δf)]` with `γ`
the fibre nonlinear coefficient. `model` selects the response
(`:bw`/`:tabulated`/`:hc`/`:la`, as a `Symbol` or a string, or a
[`RamanResponseModel`](@ref)); for `:la` the
gain is the copolarized gain. `fR = nothing` takes the model's own Raman fraction. The
Raman gain coefficient is direction-symmetric, so `dir` (`:forward`/`:back`) is
validated but does not change the value. Requires a core with a defined Kerr index `n₂`
(silica / SiGe); a fluorine-doped core surfaces the material layer's
`UnsupportedPropertyError`. Uncertain `T_K` lifts through `Particles`.
"""
function nl_gain(::Val{:raman}, cs::FiberCrossSection, f, Δf, dir;
                 T_K = FIBER_T_REF_K_DEFAULT, model = :bw,
                 fR::Union{Nothing,Real} = nothing)
    _check_nl_direction(dir)
    _nonlinear_cross_section(cs)
    λ_pump = u.c / f
    γ = _nonlinear_coefficient(cs, λ_pump, T_K)
    return _g_R(_raman_model(model), 2π * Δf, γ; fR = fR)
end

# ── Polarization-resolved Raman gain ────────────────────────────────────────
#
# bibkey:lin2006a, Eq. 1, contracted with a pump of unit-trace coherency ρ in real local
# transverse axes, gives the gain operator acting on the scattered field
#
#     K_R = g⊥·I + (g∥ − 2g⊥)·ρ + g⊥·ρᵀ,    g∥ = g_a + g_b,    g⊥ = g_b/2,
#
# with g_{a,b} = 2γ·f_R·Im R̃_{a,b}(Ω). The transpose is not ρ: for elliptical light the
# two differ, and with real axes they give the circular gains of bibkey:mandelbaum2006a,
# Table 1. γ is the coefficient `nl_gain` uses, so g∥ is the scalar `:la` gain.

# The vector-capable model selected by `model`; the single-band responses have no
# anisotropic part.
function _raman_vector_model(model)
    m = _raman_model(model)
    m isa LinAgrawal || throw(UnsupportedPropertyError(
        "polarization-resolved Raman gain", "the $(nameof(typeof(m))) response (use :la)"))
    return m
end

# The coefficients of (I, ρ, ρᵀ) in K_R, in W⁻¹m⁻¹, with Im R̃(Ω) written as
# (Im R̃(Ω)/Ω)·w: w = Ω gives the gain, and w = |Ω|·N(Ω) the spontaneous source.
function _raman_structure(cs, f, Δf, dir, w; T_K, model, fR)
    _check_nl_direction(dir)
    _nonlinear_cross_section(cs)
    m = _raman_vector_model(model)
    γ = _nonlinear_coefficient(cs, u.c / f, T_K)
    p = _la_im_parts_per_Ω(2π * Δf)
    scale = 2γ * something(fR, _raman_fraction(m)) * w
    return (I = scale * p.b / 2, rho = scale * p.a, rhoT = scale * p.b / 2)
end

_nl_gain_coefficients(::Val{:raman}, cs, f, Δf, dir; T_K, model = :la, fR = nothing) =
    _raman_structure(cs, f, Δf, dir, 2π * Δf; T_K, model, fR)

# Each coefficient times its phonon factor: n_th + 1 on the Stokes side and n_th on the
# anti-Stokes side, both positive, and finite at Δf = 0 (see `_thermal_weight`).
_nl_source_coefficients(::Val{:raman}, cs, f, Δf, dir; T_K, model = :la, fR = nothing) =
    _raman_structure(cs, f, Δf, dir, _thermal_weight(2π * Δf, T_K); T_K, model, fR)

_nl_spectral_line(::Val{:raman}, cs, f, dir; T_K, model = :la, fR = nothing) = nothing

"""
    nl_intensity(:raman, fiber, f, Δf, dir, s, I; T_K=fiber.T_ref_K, model=:bw,
                 fR=nothing, quantized=true, pump_depletion=false, α=nothing,
                 α_signal=nothing, channel=nothing) -> dBc/Hz

Single-sided spontaneous-Raman noise PSD at a receiver, relative to the pump carrier, at
offset `Δf` (Hz), for light scattered along `s` meters by a pump of intensity `I` (W/m²).
`dir` places the receiver: at the far end for `:forward` light and at the launch end for
`:back` light. The pump attenuates at `α` up to each scattering point and the scattered
light at `α_signal` from there to the receiver, so the noise grows with the collection
length

```math
\\mathcal{L}_f = \\frac{e^{-\\alpha_s s} - e^{-\\alpha_p s}}{\\alpha_p - \\alpha_s}, \\qquad
\\mathcal{L}_b = \\frac{1 - e^{-(\\alpha_p + \\alpha_s) s}}{\\alpha_p + \\alpha_s}.
```

`α` (1/m) defaults to [`smf28_attenuation`](@ref) at the pump wavelength. `α_signal`
defaults to `α` when `α` is given, and otherwise to `smf28_attenuation` at the scattered
wavelength, which must then lie in that fit's calibration band. With `pump_depletion`,
the noise is amplified by the fixed-pump gain over the pump-only length
``(1 - e^{-\\alpha_p s})/\\alpha_p``. Uncertain `T_K` lifts through `Particles`.

The result is the noise in one polarization mode, the one copolarized with the pump, at
the copolarized gain ``g_\\parallel``. A receiver that detects both polarizations also
counts the cross-polarized mode, which adds ``g_\\perp/g_\\parallel`` times as much. In
silica that ratio is below 0.05 near the 13 THz gain peak, about 0.3 below 1 THz, and at
most 3/4. [`nl_coherency`](@ref) with `model = :la` resolves both modes within ±15 THz.
"""
function nl_intensity(::Val{:raman}, fiber::Fiber, f, Δf, dir, s, I;
                      T_K = fiber.T_ref_K, model = :bw, fR::Union{Nothing,Real} = nothing,
                      quantized::Bool = true, pump_depletion::Bool = false,
                      α = nothing, α_signal = nothing, channel = nothing)
    _check_nl_direction(dir)
    cs = _nonlinear_cross_section(fiber)
    λ  = u.c / f
    α_p = isnothing(α) ? smf28_attenuation(λ) : α
    L_pump = _loss_length(s, α_p)
    L_rx(δf) = _receiver_length(dir, s, α_p, _scattered_attenuation(α, α_signal, f - δf))
    P_pump = I * mode_area_eff(cs, λ, T_K)
    ratio_at(δf) = _nl_noise_ratio(
        nl_gain(Val(:raman), cs, f, δf, dir; T_K = T_K, model = model, fR = fR),
        f, δf, T_K, L_rx(δf), L_pump, P_pump;
        quantized = quantized, pump_depletion = pump_depletion)
    isnothing(channel) || return _nl_channel_integral(ratio_at, channel[1], channel[2])
    return 10 * log10(ratio_at(Δf))
end

"""
    raman_threshold(fiber, f, s; T_K=fiber.T_ref_K, α=nothing, model=:bw) -> W

Stimulated-Raman power threshold `P_th = G_th / (g_R,peak · L_eff)`,
with `g_R,peak` the modal Raman gain at the 13.2 THz peak and `L_eff` the forward
effective length over `s` (m). [bibkey:smith1972a](@cite).
"""
function raman_threshold(fiber::Fiber, f, s; T_K = fiber.T_ref_K, α = nothing, model = :bw)
    cs = _nonlinear_cross_section(fiber)
    λ  = u.c / f
    α_use  = isnothing(α) ? smf28_attenuation(λ) : α
    g_peak = nl_gain(Val(:raman), cs, f, RAMAN_PEAK_OMEGA / (2π), :forward;
                     T_K = T_K, model = model)
    return RAMAN_THRESHOLD_G / (g_peak * _effective_length_forward(s, α_use))
end
