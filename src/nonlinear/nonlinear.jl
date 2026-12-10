"""
Unified nonlinear-scattering API for stimulated Raman and Brillouin processes.

Two verbs, split by layer:

  - `nl_gain(kind, cs, f, Δf, dir; …)` — the *stimulated* modal gain coefficient
    at pump optical frequency `f` and frequency offset `Δf`, in W⁻¹m⁻¹. A
    cross-section quantity: gain per unit length per unit pump power, with no
    fibre length or pump power entering.
  - `nl_intensity(kind, fiber, f, Δf, dir, s, I; …)` — the single-sided noise
    power spectral density relative to the pump carrier, in dBc/Hz, at a receiver
    for a pump of intensity `I` injected at `s = 0` and scattering along `s` meters.
    A fibre quantity: it accumulates the spontaneous (and thermal) scattering along
    the fibre, with the pump decaying up to each scattering point and the scattered
    light decaying on its way to the receiver.

`kind` is `:raman` or `:brillouin`; the per-kind physics lives in `raman.jl`
and `brillouin.jl`, selected by dispatch on `Val(kind)`. `dir` is `:forward`
or `:back` (Stokes propagation direction).
"""

const _NL_KINDS = (:raman, :brillouin)
const _NL_DIRECTIONS = (:forward, :back)

function _nonlinear_cross_section(cs::FiberCrossSection)
    isempty(_mcm_particle_sites(cs, "cross_section")) || throw(ArgumentError(
        "nonlinear calculations require a scalar cross section; select a physical sample first"))
    return cs
end

function _nonlinear_cross_section(fiber::Fiber)
    samples = getfield(fiber, :_samples)
    samples === nothing && return _nonlinear_cross_section(fiber.cross_section)
    cs = _nonlinear_cross_section(first(samples).cross_section)
    all(sample -> isequal(_nonlinear_cross_section(sample.cross_section), cs), samples) ||
        throw(ArgumentError("nonlinear calculations do not support a varying fiber cross section; " *
                            "select a physical sample with scalarize(fiber, i)"))
    return cs
end

# A process kind or a direction, as a Symbol or as a string from a caller without Symbols.
const _NLName = Union{Symbol,AbstractString}

_check_nl_direction(dir::Symbol) =
    dir in _NL_DIRECTIONS ||
        throw(ArgumentError("dir must be :forward or :back; got :$(dir)"))

# ── Shared scattering physics ───────────────────────────────────────────────

"""
    thermal_phonon_number(Ω, T_K) -> dimensionless

Bose-Einstein occupancy `n_th(Ω, T) = 1 / (exp(ħ|Ω| / k_B T) − 1)` of the
phonon band at angular-frequency offset `Ω` (rad/s) and temperature `T_K` (K).
At the Brillouin band (Ω ≈ 2π·11 GHz, 300 K) `n_th ≈ 560`; at the Raman peak
(2π·13.2 THz) `n_th ≈ 0.1`. Uncertain `T_K` lifts through `Particles` (no
per-particle branch — large `ħ|Ω|/k_BT` sends `expm1` to `Inf` and `n_th` to 0).
"""
function thermal_phonon_number(Ω, T_K)
    x = u.ħ * abs(Ω) / (u.kB * T_K)
    return 1 / expm1(x)
end

# |Ω|·N(Ω) in rad/s, with the phonon factor N = n_th + 1 on the Stokes side (Ω > 0) and
# n_th on the anti-Stokes side. |Ω|·n_th tends to k_B·T/ħ as Ω → 0, so a gain that
# vanishes linearly at the pump gives a finite source there rather than 0·∞.
function _thermal_weight(Ω, T_K)
    rate = u.kB * T_K / u.ħ
    thermal = iszero(Ω) ? rate : abs(Ω) / expm1(abs(Ω) / rate)
    return Ω > 0 ? thermal + Ω : thermal
end

"""
    _effective_length_forward(L, α) -> m

Integrate the relative pump power over `L` meters with pump power attenuation `α` (1/m).
The pump-only length ``(1-e^{-α L})/α`` enters the stimulated gain exponent for either
Stokes propagation direction and tends to `L` as `α → 0`.
"""
_effective_length_forward(L, α) = α > 1e-12 ? -expm1(-α * L) / α : float(L)

"""
    _effective_length_backward(L, α_pump, α_signal=α_pump) -> m

Compute the collection length ``(1-e^{-(α_p+α_s)L})/(α_p+α_s)`` for low-gain backward
spontaneous scattering. The power attenuation coefficients `α_pump` and `α_signal` (1/m)
account for pump loss before scattering and signal loss on the return path.
"""
function _effective_length_backward(L, α_pump, α_signal = α_pump)
    return _loss_length(L, α_pump + α_signal)
end

# ∫₀ᴸ e^{−αz} dz, for either sign of α.
_loss_length(L, α) = iszero(α) ? float(L) : -expm1(-α * L) / α

"""
    _receiver_length(dir, L, α_pump, α_signal) -> m

The collection length ``\\int_0^L e^{-\\alpha_p z} e^{-\\alpha_s \\ell(z)}\\,dz`` of light
scattered along `L` meters: the pump attenuates at `α_pump` up to the scattering point
`z`, and the scattered light at `α_signal` over the distance ``\\ell`` to its receiver, at
the far end for `:forward` light and at the launch end for `:back` light (both 1/m):

```math
\\mathcal{L}_f = \\frac{e^{-\\alpha_s L} - e^{-\\alpha_p L}}{\\alpha_p - \\alpha_s}, \\qquad
\\mathcal{L}_b = \\frac{1 - e^{-(\\alpha_p + \\alpha_s) L}}{\\alpha_p + \\alpha_s}.
```
"""
function _receiver_length(dir::Symbol, L, α_pump, α_signal)
    dir === :forward && return exp(-α_signal * L) * _loss_length(L, α_pump - α_signal)
    return _effective_length_backward(L, α_pump, α_signal)
end

# The scattered light's attenuation (1/m) at frequency `ν_s`: `α_signal` if given, else
# the single attenuation `α` if given, else the SMF-28 fit at the scattered wavelength.
function _scattered_attenuation(α, α_signal, ν_s)
    isnothing(α_signal) || return α_signal
    isnothing(α) || return α
    λ_s, band = u.c / ν_s, SMF28_ATTENUATION_VALIDITY
    band.lo <= λ_s <= band.hi || throw(ArgumentError(
        "the scattered wavelength $(λ_s) m lies outside the SMF-28 attenuation fit, " *
        "[$(band.lo), $(band.hi)] m; pass its attenuation as α_signal"))
    return smf28_attenuation(λ_s)
end

"""
    _nonlinear_coefficient(cs, λ, T_K) -> W⁻¹m⁻¹

Fibre nonlinear coefficient `γ = (2π/λ)·n₂/A_eff` from the core Kerr index
`n₂` = [`core_kerr_coefficient`](@ref) and the effective mode area
[`mode_area_eff`](@ref). `λ` is the vacuum wavelength (m), `T_K` the
temperature (K).
"""
_nonlinear_coefficient(cs, λ, T_K) =
    (2π / λ) * core_kerr_coefficient(cs, λ, T_K) / mode_area_eff(cs, λ, T_K)

# ── Shared 1-D quadrature (Raman-model setup and channel-noise integrals) ────

"Trapezoidal integral of `y` over a possibly non-uniform grid `x`."
function _trapz(y::AbstractVector, x::AbstractVector)
    @assert length(y) == length(x)
    s = zero(promote_type(eltype(y), eltype(x)))
    @inbounds for i in firstindex(y):lastindex(y)-1
        s += (y[i] + y[i+1]) * (x[i+1] - x[i]) / 2
    end
    return s
end

"Composite Simpson integral of `y` over a possibly non-uniform grid `x`."
function _simpson(y::AbstractVector, x::AbstractVector)
    n = length(y)
    @assert n == length(x)
    n < 2 && return zero(promote_type(eltype(y), eltype(x)))
    n == 2 && return (x[2] - x[1]) * (y[1] + y[2]) / 2
    s = zero(promote_type(eltype(y), eltype(x)))
    i = firstindex(y)
    last = lastindex(y)
    @inbounds while i + 2 <= last
        h0 = x[i+1] - x[i]
        h1 = x[i+2] - x[i+1]
        h  = h0 + h1
        s += h / 6 * ((2 - h1 / h0) * y[i] +
                      (h^2 / (h0 * h1)) * y[i+1] +
                      (2 - h0 / h1) * y[i+2])
        i += 2
    end
    if i < last
        s += (x[last] - x[last-1]) * (y[last-1] + y[last]) / 2
    end
    return s
end

"""
    _nl_noise_ratio(g_modal, f, Δf, T_K, L_rx, L_pump, P_pump; quantized,
                    pump_depletion) -> 1/Hz

Single-sided spontaneous-scattering noise power spectral density at the receiver relative
to the pump power, `S_noise(Δf)/P_pump`. `g_modal` is the modal gain (W⁻¹m⁻¹), `L_rx` the
collection length of `_receiver_length` (m), `L_pump` the pump-only length
``(1 - e^{-\\alpha_p L})/\\alpha_p`` (m), and `P_pump` the pump power (W). With `quantized`,
the Stokes band carries `(n_th+1)` and anti-Stokes `n_th`; without it, `n_th` alone. With
`pump_depletion`, the noise is amplified by the fixed-pump gain over the pump-only length,
``(e^{g P L_p} - 1)/(g P L_p)``: exact for forward light without signal loss, and the
low-gain result in the limit. It accounts for this process only, not simultaneous
depletion by co- and counter-propagating conversion.
"""
function _nl_noise_ratio(g_modal, f, Δf, T_K, L_rx, L_pump, P_pump;
                         quantized::Bool, pump_depletion::Bool)
    ω_s  = 2π * (f - Δf)
    n_th = thermal_phonon_number(2π * abs(Δf), T_K)
    N    = Δf > 0 ? (quantized ? n_th + 1 : n_th) : n_th
    g    = abs(g_modal)
    pump_depletion && !iszero(L_pump) &&
        return u.ħ * ω_s * (L_rx / L_pump) * expm1(g * P_pump * L_pump) * N / P_pump
    return u.ħ * ω_s * g * L_rx * N
end

"""
    _nl_channel_integral(ratio_at, Δf_lo, Δf_hi; n_points=201) -> dBc

Band-integrated noise-to-pump ratio `10·log10(∫ ratio dν)` over `[Δf_lo, Δf_hi]`,
where `ratio_at(Δf)` is the per-Hz noise ratio. Returns dBc (not dBc/Hz).
"""
function _nl_channel_integral(ratio_at, Δf_lo, Δf_hi; n_points::Int = 201)
    isodd(n_points) || (n_points += 1)
    Δfs = collect(range(Δf_lo, Δf_hi; length = n_points))
    return 10 * log10(_simpson(ratio_at.(Δfs), Δfs))
end

# ── Unified dispatch entry points ───────────────────────────────────────────

"""
    nl_gain(kind, cs, f, Δf, dir; kwargs...) -> W⁻¹m⁻¹

Stimulated modal gain coefficient of nonlinear process `kind` (`:raman` or
`:brillouin`) at pump optical frequency `f` (Hz), frequency offset `Δf` (Hz,
positive = Stokes), and Stokes propagation direction `dir` (`:forward` or
`:back`). `kind` and `dir` may also be strings. Returns the gain per unit length per
unit pump power, W⁻¹m⁻¹. Concrete methods live in `raman.jl` and `brillouin.jl`; see
those for per-kind keywords.

The pump wavelength `c / f` must lie in the range of the core glass, 1.3 µm to 1.7 µm for
germania-doped silica, and for `:raman` also at most 1.6 µm, where the Kerr index of silica
is modeled; outside, the call throws an `ArgumentError`.
"""
nl_gain(kind::_NLName, cs::FiberCrossSection, f, Δf, dir::_NLName; kwargs...) =
    nl_gain(Val(Symbol(kind)), cs, f, Δf, Symbol(dir); kwargs...)
nl_gain(::Val{K}, cs, f, Δf, dir; kwargs...) where {K} =
    throw(ArgumentError("unknown nonlinear kind :$(K); use :raman or :brillouin"))

"""
    nl_intensity(kind, fiber, f, Δf, dir, s, I; kwargs...) -> dBc/Hz

Single-sided noise power spectral density (relative to the pump carrier, dBc/Hz)
of nonlinear process `kind` at frequency offset `Δf` (Hz), for light scattered along
`s` (m) by a pump of intensity `I` (W/m²) injected at `s = 0`. The scattered light
travels in `dir` to a receiver at `s` (`:forward`) or back at `0` (`:back`). `kind`
and `dir` may also be strings. Concrete
methods live in `raman.jl` and `brillouin.jl`.

Spontaneous scattering grows in proportion to the pump, so the result, being relative to
the pump, is the same for any `I`. The pump wavelength obeys the same limits as for
[`nl_gain`](@ref).
"""
nl_intensity(kind::_NLName, fiber::Fiber, f, Δf, dir::_NLName, s, I; kwargs...) =
    nl_intensity(Val(Symbol(kind)), fiber, f, Δf, Symbol(dir), s, I; kwargs...)
nl_intensity(::Val{K}, fiber, f, Δf, dir, s, I; kwargs...) where {K} =
    throw(ArgumentError("unknown nonlinear kind :$(K); use :raman or :brillouin"))

# ── Swept-offset spectra ────────────────────────────────────────────────────

"""
    _fiber_without_path(fiber) -> Fiber

Copy of `fiber` with `path` replaced by `nothing`. `path` (the compiled
geometry) is the memory-heavy part of a `Fiber`; the spectrum structs retain
the lightweight cross section, reference temperature, domain and uncertainty
provenance, not the geometry itself. For a sampled fiber with a fixed cross
section, the stored domain is its nominal reference domain.
"""
_fiber_without_path(fiber::Fiber) =
    Fiber(nothing, _nonlinear_cross_section(fiber), fiber.T_ref_K, fiber.s_start, fiber.s_end,
          false, false, fiber.uncertainty, fiber.sample_index, nothing, nothing)

"""
    NonlinearGainSpectrum

Result of a swept-offset [`nl_gain`](@ref) call: the stimulated modal gain
coefficient (W⁻¹m⁻¹) of nonlinear process `kind` sampled over a grid of
frequency offsets `Δf` at a fixed pump frequency.

# Fields
- `kind::Symbol` — `:raman` or `:brillouin`.
- `f_Hz::Float64` — fixed pump optical frequency (Hz).
- `offset_Hz::AbstractVector` — swept offset grid `Δf` (Hz, positive = Stokes).
- `gain::AbstractVector` — modal gain at each offset (W⁻¹m⁻¹); its entries carry
  `Particles` when `T_K` is uncertain.
- `direction::Symbol` — Stokes propagation direction (`:forward` or `:back`).
- `cross_section::FiberCrossSection` — the cross section `nl_gain` was called
  with, retained for plot annotation and reproduction. `nl_gain` is a
  cross-section quantity (no fibre length or pump power enters), so there is
  no enclosing `Fiber` to record here — see [`NonlinearIntensitySpectrum`](@ref)
  for the fibre-level counterpart.
- `params::NamedTuple` — the keyword arguments forwarded to `nl_gain` (e.g.
  `T_K`, `model`, `fR`), retained for reproduction and plot annotation.
"""
struct NonlinearGainSpectrum{V<:AbstractVector,G<:AbstractVector,P<:NamedTuple}
    kind::Symbol
    f_Hz::Float64
    offset_Hz::V
    gain::G
    direction::Symbol
    cross_section::FiberCrossSection
    params::P
end

"""
    NonlinearIntensitySpectrum

Result of a swept-offset [`nl_intensity`](@ref) call: the single-sided noise
power spectral density relative to the pump carrier (dBc/Hz) of nonlinear
process `kind`, sampled over a grid of frequency offsets `Δf`.

# Fields
- `kind::Symbol` — `:raman` or `:brillouin`.
- `f_Hz::Float64` — fixed pump optical frequency (Hz).
- `offset_Hz::AbstractVector` — swept offset grid `Δf` (Hz, positive = Stokes).
- `psd::AbstractVector` — noise PSD at each offset (dBc/Hz); its entries carry
  `Particles` when `T_K` is uncertain.
- `direction::Symbol` — Stokes propagation direction (`:forward` or `:back`).
- `fiber::Fiber` — the fibre `nl_intensity` was called with, retained for plot
  annotation and reproduction, with `path` replaced by `nothing` (the compiled
  geometry is the memory-heavy part and plays no role in the spectrum).
- `s::Float64` — observation position along the fibre (m).
- `intensity::Float64` — pump intensity `I` (W/m²).
- `params::NamedTuple` — the keyword arguments forwarded to `nl_intensity`.
"""
struct NonlinearIntensitySpectrum{V<:AbstractVector,P<:AbstractVector,F<:Fiber,K<:NamedTuple}
    kind::Symbol
    f_Hz::Float64
    offset_Hz::V
    psd::P
    direction::Symbol
    fiber::F
    s::Float64
    intensity::Float64
    params::K
end

"""
    nl_gain(kind, cs, f, Δf::AbstractVector, dir; kwargs...) -> NonlinearGainSpectrum

Swept-offset form of [`nl_gain`](@ref): broadcast the scalar gain across the
offset grid `Δf` (Hz) at fixed pump frequency `f` (Hz) and bundle the result
with its parameters in a [`NonlinearGainSpectrum`](@ref). Per-kind keywords are
forwarded unchanged. A `Bifrost` extension provides a `Plots.jl` recipe so the
spectrum can be passed directly to `plot`/`plot!`.
"""
function nl_gain(kind::_NLName, cs::FiberCrossSection, f, Δf::AbstractVector,
                 dir::_NLName; kwargs...)
    kind, dir = Symbol(kind), Symbol(dir)
    _nonlinear_cross_section(cs)
    gain = [nl_gain(kind, cs, f, δf, dir; kwargs...) for δf in Δf]
    return NonlinearGainSpectrum(kind, Float64(f), collect(Δf), gain, dir, cs, (; kwargs...))
end

"""
    nl_intensity(kind, fiber, f, Δf::AbstractVector, dir, s, I; kwargs...)
        -> NonlinearIntensitySpectrum

Swept-offset form of [`nl_intensity`](@ref): broadcast the scalar noise PSD
across the offset grid `Δf` (Hz) at fixed pump frequency `f` (Hz), observation
position `s` (m), and pump intensity `I` (W/m²), and bundle the result in a
[`NonlinearIntensitySpectrum`](@ref). Per-kind keywords are forwarded unchanged.
A `Bifrost` extension provides a `Plots.jl` recipe for direct `plot`/`plot!`.
"""
function nl_intensity(kind::_NLName, fiber::Fiber, f, Δf::AbstractVector, dir::_NLName,
                      s, I; kwargs...)
    kind, dir = Symbol(kind), Symbol(dir)
    _nonlinear_cross_section(fiber)
    psd = [nl_intensity(kind, fiber, f, δf, dir, s, I; kwargs...) for δf in Δf]
    return NonlinearIntensitySpectrum(kind, Float64(f), collect(Δf), psd, dir,
                                      _fiber_without_path(fiber), Float64(s), Float64(I),
                                      (; kwargs...))
end
