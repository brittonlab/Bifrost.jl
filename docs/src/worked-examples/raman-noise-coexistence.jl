### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# ╔═╡ 5ce0b547-9047-43f0-bbb3-9187d4e8915c
md"""
# [Raman noise when quantum and classical signals share a fiber](@id worked-raman)

A quantum channel may carry well under one photon per time slot, so a few stray photons per
second at its receiver can already degrade it. A classical channel on the same fiber
launches milliwatts, and silica scatters a small fraction of that light spontaneously, by
the Raman effect, into every other wavelength. This page asks how many noise photons per
second a classical channel puts into a quantum channel, and where on the wavelength axis to
place the two so that the number is small.

Experiments that place quantum channels in the O-band, near 1310 nm, beside classical
channels in the C-band, near 1550 nm, are the setting [bibkey:thomas2023a](@cite),
[bibkey:thomas2024a](@cite). The page writes the noise a pump produces as a function of
the offset between the two wavelengths, evaluates it for one classical channel on 25 km
of fiber, compares candidate quantum wavelengths, and checks the answer against a
published measurement.

!!! note "Sign convention"
    Bifrost measures the offset ``\Delta f = f_\mathrm{pump} - f_\mathrm{quantum}``
    in hertz.
    A positive offset is a Stokes shift, to a longer wavelength than the pump, and a
    negative offset is an anti-Stokes shift, to a shorter one.
"""

# ╔═╡ dc0d39e3-e0c2-4ecc-8dd5-8d34a84eb623
md"""
## Where the noise comes from

A pump photon of frequency ``f`` may give up a quantum ``\hbar\Omega`` to a vibration of the
glass and emerge at the lower frequency ``f - \Omega/2\pi``, a Stokes photon. It may instead
absorb a vibration that heat has already excited and emerge at the higher frequency, an
anti-Stokes photon. The first process needs no vibration to be present beforehand, so it is
weighted by ``n_\mathrm{th} + 1``, with ``n_\mathrm{th}`` the thermal occupation of the
vibration. The second needs one, so it is weighted by ``n_\mathrm{th}`` alone. Bifrost gives
the occupation, at angular-frequency offset ``\Omega`` and temperature ``T``, as the
Bose-Einstein value from [`thermal_phonon_number`](@ref):

```math
n_\mathrm{th} = \frac{1}{e^{\hbar|\Omega|/k_B T} - 1}
```

Silica's vibrations are broad, so the scattering has a gain spectrum ``g_R(\Delta f)``, in
``\mathrm{W^{-1}\,m^{-1}}``, that [`nl_gain`](@ref) evaluates from a model of the Raman
response of silica. The noise power per unit bandwidth at the quantum frequency ``f_q``,
divided by the pump power, is

```math
\frac{S(\Delta f)}{P_\mathrm{pump}}
= \hbar\,2\pi f_q\,\lvert g_R(\Delta f)\rvert\,L_\mathrm{eff}\,N,
\qquad
N = \begin{cases}
n_\mathrm{th} + 1 & \Delta f > 0 \\
n_\mathrm{th} & \Delta f < 0,
\end{cases}
```

for an undepleted pump. This is the light generated in the mode copolarized with the
pump. The pump loses power on the way to each scattering point, and the scattered
light loses power on its way to the receiver. For fiber length ``L`` and power
attenuation coefficients ``\alpha_p`` and ``\alpha_q`` at the pump and quantum
wavelengths, respectively, the collection lengths at the far and launch ends are

```math
L_\text{forward} = \frac{e^{-\alpha_q L}-e^{-\alpha_p L}}{\alpha_p-\alpha_q},
\qquad
L_\text{back} = \frac{1-e^{-(\alpha_p+\alpha_q)L}}{\alpha_p+\alpha_q}.
```

For equal losses, the forward length is ``L e^{-\alpha_p L}``. [`nl_intensity`](@ref)
uses the loss at each wavelength by default and returns ``10\log_{10}(S/P_\mathrm{pump})``
in dBc/Hz. An explicit `α` sets a common attenuation, and `α_signal` overrides it for
the scattered light. Supplement 1 of [bibkey:thomas2024a](@cite) gives the two
collection lengths in Eqs. S9 and S10.

We use the many-mode Hollenbeck–Cantrell response, `model = :hc`, which covers offsets
up to 40 THz [bibkey:hollenbeck2002a](@cite). The tabulated response ends at 30 THz,
and the polarization-resolved Lin–Agrawal response ends at 15 THz. The single
damped oscillator, `:bw`, extends beyond these ranges, where it lacks the measured
spectrum's multiple peaks. At 297.15 K, the thermal occupation falls between the
Raman peak and the offsets of an O-band channel:
"""

# ╔═╡ 9c75568e-0e39-487c-9e5b-69dc3e0cbe04
begin
    n_th_13THz = thermal_phonon_number(2π * 13.2e12, 297.15)
    n_th_35THz = thermal_phonon_number(2π * 35e12, 297.15)
    Text("""
    thermal phonon number at 13.2 THz: $(round(n_th_13THz; sigdigits = 3))
    thermal phonon number at 35 THz: $(round(n_th_35THz; sigdigits = 3))
    """)
end

# ╔═╡ c7ee2510-626f-48f9-8165-ee956999f695
md"""
An anti-Stokes channel 35 THz from the pump therefore starts from a factor of about 40 fewer
vibrations than one at the Raman peak, before the gain spectrum is applied. Stokes
scattering has no such suppression, because its weight stays above one.
"""

# ╔═╡ 517f90d8-7a3b-41e0-b230-5c80817f55a3
md"""
## One classical channel on 25 km of fiber

Take a classical pump on a straight 25 km span of standard single-mode fiber. The two
controls set its wavelength and launch power; the static page shows the starting values.
"""

# ╔═╡ 7e498689-1483-4484-a5d2-87efb25e8643
@bind pump_wavelength_nm PlutoUI.Slider(1530:5:1575; default = 1550, show_value = true)

# ╔═╡ 172f4f12-51d6-48fd-a1d6-081eb2d93ab7
@bind launch_power_mW PlutoUI.Slider(0.5:0.5:20; default = 1.0, show_value = true)

# ╔═╡ 6e8cf950-be5b-4cb8-98ff-80807203deee
md"""
Build the fiber with [`PathModel`](@ref), [`straight!`](@ref), [`FiberModel`](@ref) and
[`SMF28`](@ref), and realize it with [`solve`](@ref solve(::FiberModel)). The pump intensity
is its power divided by the effective mode area from [`mode_area_eff`](@ref), in square
meters, at the pump wavelength.
"""

# ╔═╡ 58011bcd-803c-4fd5-8b08-c49f7ba45339
begin
    length_m = 25e3
    T_ref_K = 297.15
    path = PathModel()
    straight!(path; length = length_m)
    model = FiberModel(path; cross_section = SMF28(), T_ref_K = T_ref_K)
    fiber = solve(model)
    A_eff_m2 = mode_area_eff(fiber.cross_section, pump_wavelength_nm * 1e-9, T_ref_K)
end

# ╔═╡ 69d8aa8f-17bc-4ee5-90a3-42ab537e5d25
md"""
Place the quantum channel at 1310 nm, the common O-band choice, and compute the offset.
"""

# ╔═╡ ee55e01e-64e8-48ac-936a-a512829506ed
begin
    pump_wavelength_m = pump_wavelength_nm * 1e-9
    quantum_wavelength_m = 1310e-9
    power_W = launch_power_mW * 1e-3
    intensity_W_m2 = power_W / A_eff_m2
    f_pump_Hz = u.c / pump_wavelength_m
    f_quantum_Hz = u.c / quantum_wavelength_m
    offset_Hz = f_pump_Hz - f_quantum_Hz
    offset_THz = offset_Hz / 1e12
end

# ╔═╡ 1b205f0b-a099-4926-9eed-24ca51d6eab6
md"""
The offset is negative, so the quantum channel sits on the anti-Stokes side. To see the
formula of the previous section at work, evaluate each factor of it, using the model of
[bibkey:hollenbeck2002a](@cite), and compare the product with `nl_intensity`.
"""

# ╔═╡ 3475c90a-0ff1-4a0e-98c4-41a1fa18100d
begin
    gain_1_W_m = nl_gain(
        :raman, fiber.cross_section, f_pump_Hz, offset_Hz, :forward; model = :hc
    )
    α_p = smf28_attenuation(pump_wavelength_m)
    α_q = smf28_attenuation(quantum_wavelength_m)
    Δα = α_p - α_q
    L_eff_m = exp(-α_q * length_m) *
              (iszero(Δα) ? length_m : -expm1(-Δα * length_m) / Δα)
    n_th = thermal_phonon_number(2π * abs(offset_Hz), T_ref_K)
    occupation = offset_Hz > 0 ? n_th + 1 : n_th  # Stokes side : anti-Stokes side
    noise_ratio_1_Hz = u.ħ * 2π * f_quantum_Hz * abs(gain_1_W_m) * L_eff_m * occupation
    noise_by_hand_dBc_Hz = 10 * log10(noise_ratio_1_Hz)
    noise_dBc_Hz = nl_intensity(
        :raman, fiber, f_pump_Hz, offset_Hz, :forward, length_m, intensity_W_m2; model = :hc
    )
    Text("""
    by hand: $(round(noise_by_hand_dBc_Hz; digits = 3)) dBc/Hz
    nl_intensity: $(round(noise_dBc_Hz; digits = 3)) dBc/Hz
    """)
end

# ╔═╡ 15fd1b54-514e-4e74-a186-fe2bb7d33472
md"""
Both are the noise power per hertz relative to the pump power, in dBc/Hz. A receiver sees
the noise integrated over its filter. Integrate over a 50 GHz band, the filter width of the
experiments cited above [bibkey:thomas2023a](@cite), with the `channel` keyword, which
returns the band-integrated ratio in dBc. Keep the band clear of the pump's own frequency,
a zero offset: a band that contains it is outside the model, and returns `NaN` or a
meaningless number, with no error. Dividing the noise power by the energy
``2\pi\hbar f_q`` of one quantum photon gives the rate of noise photons, in photons per
second, at the filter output before any detector efficiency.
"""

# ╔═╡ 8b89ce39-470c-4a92-bc16-83e6d40042c2
begin
    receiver_bandwidth_Hz = 50e9
    offset_lo_Hz = offset_Hz - receiver_bandwidth_Hz / 2
    offset_hi_Hz = offset_Hz + receiver_bandwidth_Hz / 2
    noise_dBc = nl_intensity(
        :raman, fiber, f_pump_Hz, offset_Hz, :forward, length_m, intensity_W_m2;
        model = :hc, channel = (offset_lo_Hz, offset_hi_Hz)
    )
    noise_photons_s = power_W * 10^(noise_dBc / 10) / (u.ħ * 2π * f_quantum_Hz)
end

# ╔═╡ 7154f02c-9d57-42ee-8f00-2b6d24a6938c
md"""
The noise-to-pump ratio does not depend on the launch power, so the rate is proportional to
it. Move the power control and the rate follows.

The temperature of a fiber in a cable is rarely known exactly. Declare it as an uncertain
input with a [`ParticleGroup`](@ref), and pass the draw to `nl_intensity` through its `T_K`
keyword. Nonlinear calculations need a scalar cross section, so only the temperature is
uncertain here. A temperature drawn about 295 K and held between 285 K and 300 K stands for a
laboratory or a buried cable; it is an assumption of this example.
"""

# ╔═╡ d7f1b1b0-73b5-490d-abe1-1c9961594b9e
begin
    group = ParticleGroup()
    newparticle!(group, "T_K", truncated(Normal(295.0, 3.0); lower = 285.0, upper = 300.0))
    draw, T_K = solve(group; nsamples = 100)
    noise_dBc_T = nl_intensity(
        :raman, fiber, f_pump_Hz, offset_Hz, :forward, length_m, intensity_W_m2;
        model = :hc, T_K = T_K, channel = (offset_lo_Hz, offset_hi_Hz)
    )
    noise_photons_s_T = power_W * 10^(noise_dBc_T / 10) / (u.ħ * 2π * f_quantum_Hz)
    Text("""
    noise photons per second, mean: $(round(pmean(noise_photons_s_T); sigdigits = 3))
    noise photons per second, spread: $(round(pstd(noise_photons_s_T); sigdigits = 2))
    """)
end

# ╔═╡ 8344866d-e87a-45b3-ac84-800697b69294
md"""
A spread of 3 K moves the anti-Stokes noise by about 5 percent, because the occupation
``n_\mathrm{th}`` at 35 THz is exponentially sensitive to temperature. A Stokes channel,
weighted by ``n_\mathrm{th} + 1``, would be far less sensitive.
"""

# ╔═╡ 6d84d54a-ca59-4ad2-97f9-f3955d8715d7
md"""
## Where to place the quantum channel

Sweep the offset instead of fixing it. Passing a vector of offsets to `nl_intensity` returns
a spectrum that `plot` draws with the offset in terahertz. The sweep covers up to 39 THz
on the anti-Stokes side and stops on the Stokes side when the scattered wavelength
reaches the 1700 nm limit of the fiber attenuation fit. It omits the pump frequency.
"""

# ╔═╡ 67bea8b9-61e6-44c6-b21d-e9913dc69e64
begin
    offsets_Hz = [δ for δ in -39e12:0.25e12:20e12 if
                  !iszero(δ) && u.c / (f_pump_Hz - δ) <= SMF28_ATTENUATION_VALIDITY.hi]
    spectrum = nl_intensity(
        :raman, fiber, f_pump_Hz, offsets_Hz, :forward, length_m, intensity_W_m2;
        model = :hc
    )
    plot(spectrum; title = "Pump at $(pump_wavelength_nm) nm", legend = false)
end

# ╔═╡ 99c28a71-5cd9-4577-808d-f260a0ace48f
md"""
The anti-Stokes noise falls as the thermal occupation and Raman gain decrease.
On the Stokes side, the Raman gain peak is visible near 13 THz. Compare five
candidate quantum channels at the same pump, launching the power set by the control, and set
the noise against the extra loss the quantum channel itself suffers over the span, from
[`smf28_attenuation_dB_per_km`](@ref).
"""

# ╔═╡ 2b91695c-be1c-4d70-bf42-05d783738f9f
begin
    candidate_wavelengths_nm = [1310.0, 1330.0, 1490.0, 1600.0, 1625.0]
    candidate_offsets_THz = map(candidate_wavelengths_nm) do λ_nm
        (f_pump_Hz - u.c / (λ_nm * 1e-9)) / 1e12
    end
    candidate_noise_photons_s = map(candidate_wavelengths_nm) do λ_nm
        f_q_Hz = u.c / (λ_nm * 1e-9)
        Δf_Hz = f_pump_Hz - f_q_Hz
        band_Hz = (Δf_Hz - receiver_bandwidth_Hz / 2, Δf_Hz + receiver_bandwidth_Hz / 2)
        dBc = nl_intensity(
            :raman, fiber, f_pump_Hz, Δf_Hz, :forward, length_m, intensity_W_m2;
            model = :hc, channel = band_Hz
        )
        power_W * 10^(dBc / 10) / (u.ħ * 2π * f_q_Hz)
    end
    candidate_wavelengths_m = candidate_wavelengths_nm .* 1e-9
    candidate_attenuation_dB_km = smf28_attenuation_dB_per_km.(candidate_wavelengths_m)
    candidate_loss_dB = candidate_attenuation_dB_km .* length_m ./ 1e3
    Text("""
    wavelength, nm: $candidate_wavelengths_nm
    offset, THz: $(round.(candidate_offsets_THz; digits = 1))
    noise, photons per second: $(round.(candidate_noise_photons_s; sigdigits = 3))
    loss over the span, dB: $(round.(candidate_loss_dB; digits = 1))
    """)
end

# ╔═╡ 05c1edc8-fe47-40f8-9fb3-7fddda9c551a
md"""
At the initial pump wavelength, the O-band channels have less Raman noise and greater
fiber loss than the Stokes channels. The noise difference is much larger than the few
decibels of additional propagation loss for the quantum signal. This trade-off motivated
the experimenters' choice of the O-band [bibkey:thomas2024a](@cite).

A channel at 1280 nm is 41 THz from a 1550 nm pump, beyond the 40 THz limit of
`:hc`. The silica Kerr coefficient limits the pump wavelength to 1600 nm. The slider
keeps both edges of every candidate's 50 GHz band within the response model and the
1260–1700 nm attenuation fit.
"""

# ╔═╡ 456f2b55-5e6a-4cea-98d4-b996e82845ee
md"""
## How much classical power is allowed

The noise formula assumes the pump is not depleted. The power at which stimulated Raman
scattering depletes it is the threshold of [bibkey:smith1972a](@cite), which
[`raman_threshold`](@ref) evaluates for this fiber, the pump, and the length.
"""

# ╔═╡ 73d21dd3-b8fa-401c-b384-51523a1c56ef
begin
    raman_threshold_W = raman_threshold(fiber, f_pump_Hz, length_m; model = :hc)
    Text("""
    threshold: $(round(raman_threshold_W; digits = 2)) W
    launch power over threshold: $(round(power_W / raman_threshold_W; sigdigits = 2))
    """)
end

# ╔═╡ 6080baa0-f8e1-41b0-8add-d4f9ab830c87
md"""
A launch of milliwatts is far below the threshold, so the undepleted formula applies. The
noise is then the limit on the classical power.

## Check against a measurement

A 400 Gbit/s signal at 1547.32 nm generated Raman noise in two spools of SMF-28 ULL.
Light scattered at 1290 nm reached the midpoint from the far end of Alice's 15.2 km
spool and from the pump end of Bob's 15.0 km spool. A 50:50 coupler mixed the two
inputs. The measured count slopes at its detectors were 79.0 and 97.9 counts/s/mW of
classical launch power. Both detectors saw light from both spools.
[bibkey:thomas2024a](@cite), Fig. 2(a) and Supplement 1, Eqs. S6–S10.

Take 1 mW at Alice's fiber input. At the measured pump loss of 4.9 dB per 30.2 km,
Alice's 15.2 km accounts for 2.47 dB. The midpoint bypass adds 1.2 dB, so Bob's
spool receives 43% of Alice's launch power.
For this calculation, assign the full measured 1290 nm arm losses (5.1 and 5.0 dB) to
distributed fiber attenuation, take unit transmission from each fiber output to the
coupler, and approximate the 60 pm filter by a rectangle of that width.

The measured noise was nearly unpolarized, so each output polarizer passes half the
total noise there. The scalar Hollenbeck–Cantrell prediction gives the copolarized
contribution generated along each spool. We illustrate the contribution from that mode
alone after polarization scrambling. A cross-polarized contribution with a ratio
``r`` to the copolarized one would multiply these slopes by ``1+r``. We use the reported
post-coupler efficiencies of −5.65 and −6.71 dB for light in the accepted polarization.
"""

# ╔═╡ c399a66f-1349-467f-8813-31003814b5e8
begin
    fiber_lengths_m = (15.2e3, 15.0e3)
    directions = (:forward, :back)
    signal_loss_dB = (5.1, 5.0)
    pump_loss_dB_m = 4.9 / sum(fiber_lengths_m)
    bypass_loss_dB = 1.2
    loss_before_bob_dB = pump_loss_dB_m * first(fiber_lengths_m) + bypass_loss_dB
    pump_W = (1e-3, 1e-3 * 10^(-loss_before_bob_dB / 10))
    spool_photons_s = map(eachindex(fiber_lengths_m)) do i
        L = fiber_lengths_m[i]
        p = PathModel()
        straight!(p; length = L)
        spool = solve(FiberModel(p; cross_section = SMF28(), T_ref_K = 297.15))
        f_p = u.c / 1547.32e-9
        f_q = u.c / 1290e-9
        offset = f_p - f_q
        bandwidth = u.c * 60e-12 / 1290e-9^2
        band = (offset - bandwidth / 2, offset + bandwidth / 2)
        I_p = pump_W[i] / mode_area_eff(spool.cross_section, 1547.32e-9, 297.15)
        dBc = nl_intensity(
            :raman, spool, f_p, offset, directions[i], L, I_p; model = :hc,
            channel = band, α = pump_loss_dB_m * log(10) / 10,
            α_signal = (signal_loss_dB[i] / L) * log(10) / 10
        )
        pump_W[i] * 10^(dBc / 10) / (u.ħ * 2π * f_q)
    end
    detector_efficiencies = 10 .^ ([-5.65, -6.71] ./ 10)
    coupler_fraction = 0.5
    analyzer_fraction = 0.5
    detector_slopes = sum(spool_photons_s) .* coupler_fraction .* analyzer_fraction .*
                      detector_efficiencies
    measured_slopes = [79.0, 97.9]
    md"""
    The two modeled fiber outputs contribute $(round(spool_photons_s[1]; digits = 1))
    (Alice) and $(round(spool_photons_s[2]; digits = 1)) (Bob) copolarized photons/s
    per mW launched.

    | Detector slope (counts/s/mW) | D1 | D2 |
    |:---|---:|---:|
    | Model | $(round(detector_slopes[1]; digits = 1)) | $(round(detector_slopes[2]; digits = 1)) |
    | Measurement | $(measured_slopes[1]) | $(measured_slopes[2]) |

    Summed over both detectors, the prediction is
    $(round(sum(detector_slopes) / sum(measured_slopes); digits = 2)) times the measurement.
    """
end

# ╔═╡ 1ddc572c-371d-4e12-925d-57af646f992e
md"""
The paper reports the steeper measured slope at D2, while the supplement lists the
higher efficiency at D1. The ratio of sums is independent of this labeling. The
comparison uses the measured receiver efficiencies, while the allocation of arm loss,
the input-power reference, and the cross-polarized contribution affect the absolute
count prediction. A measurement at this single offset cannot establish the spectral
shape.
"""

# ╔═╡ e001a860-fec6-4122-ba9c-66bb5f7fd4fa
md"""
## How steep is the anti-Stokes tail?

Two measurements sweep the receiver wavelength with a pump near 1550 nm. The
1310 nm and 1290 nm channels probe frequency shifts of about 35.4 and 39.0 THz.
To compare spectral shape, divide each trace by its own value at 1310 nm.

- Fig. 1(a) of [bibkey:thomas2023a](@cite) gives photon counts per second per mW
  of launch power per nm of filter bandwidth. The 1550 nm pump enters 25 km of
  SMF-28 at 2.05 dBm. We integrate a 0.25 nm band and divide the received power
  by the photon energy at its center. The common bandwidth and launch power
  cancel in the ratio.
- The inset of Fig. 4 of [bibkey:aleksic2015a](@cite) gives received optical power
  in dBm per 0.1 nm resolution band. The solid blue trace is the measurement,
  with a 1550.12 nm source at 3.5 dBm and 14 km of standard single-mode fiber.
  We convert the measured dBm to linear power before normalizing.

Both calculations use forward collection, the SMF-28 attenuation fit at each
wavelength, 297.15 K, and a rectangular band with the reported width. The comparison
below covers 1286–1320 nm, inside the 40 THz range of the Hollenbeck–Cantrell response.
"""

# ╔═╡ 764e084e-4645-4198-b74c-2b5055a5ffc1
function tail_band_powers(wavelengths_nm, spool_length_m, pump_nm, pump_dBm, width_nm)
    p = PathModel()
    straight!(p; length = spool_length_m)
    spool = solve(FiberModel(p; cross_section = SMF28(), T_ref_K = T_ref_K))
    f_p = u.c / (pump_nm * 1e-9)
    P = 1e-3 * 10^(pump_dBm / 10)
    I_p = P / mode_area_eff(spool.cross_section, pump_nm * 1e-9, T_ref_K)
    return map(wavelengths_nm) do λ_nm
        offset = f_p - u.c / (λ_nm * 1e-9)
        band = (f_p - u.c / ((λ_nm - width_nm / 2) * 1e-9),
                f_p - u.c / ((λ_nm + width_nm / 2) * 1e-9))
        dBc = nl_intensity(:raman, spool, f_p, offset, :forward, spool_length_m, I_p;
                           model = :hc, channel = band)
        P * 10^(dBc / 10)
    end
end

# ╔═╡ c9808cc5-ea88-42e5-b588-7fb1f16b64f8
begin
    tail_grid_nm = 1286:1320
    thomas_power = tail_band_powers(tail_grid_nm, 25e3, 1550, 2.05, 0.25)
    thomas_photons = thomas_power ./ (2π * u.ħ * u.c ./ (tail_grid_nm .* 1e-9))
    aleksic_power = tail_band_powers(tail_grid_nm, 14e3, 1550.12, 3.5, 0.1)
    data_dir = joinpath(@__DIR__, "..", "..", "data", "raman-noise-coexistence")
    thomas_trace = readdlm(joinpath(data_dir, "thomas2023-fig1a-1550nm.csv"),
                           ',', Float64; skipstart = 1)
    aleksic_trace = readdlm(joinpath(data_dir, "aleksic2015-fig4-inset.csv"),
                            ',', Float64; skipstart = 1)
    nothing
end

# ╔═╡ fc1c41aa-d85c-4279-8f9a-5beee4c6eb71
begin
    # Linear interpolation between the two adjacent digitized wavelengths.
    function thomas_reading(λ_nm)
        i = searchsortedfirst(view(thomas_trace, :, 1), λ_nm)
        λ1, y1 = thomas_trace[i - 1, :]
        λ2, y2 = thomas_trace[i, :]
        rate = y1 + (y2 - y1) * (λ_nm - λ1) / (λ2 - λ1)
        return (; rate, low = min(y1, y2), high = max(y1, y2))
    end
    thomas_1290, thomas_1310 = thomas_reading.((1290, 1310))
    thomas_ratio = thomas_1310.rate / thomas_1290.rate
    thomas_lo = thomas_1310.low / thomas_1290.high
    thomas_hi = thomas_1310.high / thomas_1290.low
    aleksic_nm = view(aleksic_trace, :, 1)
    i1290 = findfirst(==(1290), aleksic_nm)
    i1310 = findfirst(==(1310), aleksic_nm)
    dbm_1290, dbm_1310 = aleksic_trace[i1290, 2], aleksic_trace[i1310, 2]
    db_ratio(level_dBm, reference_dBm) = 10^((level_dBm - reference_dBm) / 10)
    aleksic_ratio = db_ratio(dbm_1310, dbm_1290)
    aleksic_lo = db_ratio(aleksic_trace[i1310, 3], aleksic_trace[i1290, 4])
    aleksic_hi = db_ratio(aleksic_trace[i1310, 4], aleksic_trace[i1290, 3])
    i_short = findfirst(==(1290), tail_grid_nm)
    i_ref = findfirst(==(1310), tail_grid_nm)
    thomas_model_ratio = thomas_photons[i_ref] / thomas_photons[i_short]
    aleksic_model_ratio = aleksic_power[i_ref] / aleksic_power[i_short]
    md"""
    | 1310 nm / 1290 nm | Digitized measurement | Hollenbeck–Cantrell |
    |:---|---:|---:|
    | Photon count rate, 25 km | $(round(thomas_ratio; digits = 2)) | $(round(thomas_model_ratio; digits = 2)) |
    | Optical power, 14 km | $(round(aleksic_ratio; digits = 1)) | $(round(aleksic_model_ratio; digits = 2)) |
    """
end

# ╔═╡ e34d09df-14d4-4235-b885-56fa825e82b7
let
    counts = plot(tail_grid_nm, thomas_photons ./ thomas_photons[i_ref];
                  label = "Hollenbeck–Cantrell", ylabel = "Relative photon rate",
                  title = "25 km · 0.25 nm band")
    in_view = first(tail_grid_nm) .<= thomas_trace[:, 1] .<= last(tail_grid_nm)
    scatter!(counts, thomas_trace[in_view, 1], thomas_trace[in_view, 2] ./ thomas_1310.rate;
             label = "Thomas, Fig. 1(a)", markersize = 3, markerstrokewidth = 0)
    power = plot(tail_grid_nm, aleksic_power ./ aleksic_power[i_ref];
                 label = "Hollenbeck–Cantrell", ylabel = "Relative optical power",
                 xlabel = "Receiver wavelength (nm)", title = "14 km · 0.1 nm band")
    in_view = first(tail_grid_nm) .<= aleksic_trace[:, 1] .<= last(tail_grid_nm)
    scatter!(power, aleksic_trace[in_view, 1], db_ratio.(aleksic_trace[in_view, 2], dbm_1310);
             label = "Aleksić, Fig. 4", markersize = 3, markerstrokewidth = 0)
    for (panel, ratio, lo, hi) in ((counts, thomas_ratio, thomas_lo, thomas_hi),
                                    (power, aleksic_ratio, aleksic_lo, aleksic_hi))
        scatter!(panel, [1290], [1 / ratio]; label = "Figure reading at 1290 nm",
                 yerror = ([1 / ratio - 1 / hi], [1 / lo - 1 / ratio]),
                 color = :black, markersize = 2)
    end
    plot(counts, power; layout = (2, 1), link = :x, xlims = extrema(tail_grid_nm),
         legend = :topleft, right_margin = 5 * Plots.mm, size = (690, 580))
end

# ╔═╡ 84de6ab0-a807-4f86-8fd7-3e1fc21811ff
Markdown.parse("""
In the 25 km trace, linear interpolation gives $(round(thomas_1290.rate; digits = 2)) and
$(round(thomas_1310.rate; digits = 2)) kilo-counts/(s·mW·nm) at 1290 and 1310 nm.
Choosing either neighboring digitized point at each wavelength gives ratios of
$(round(thomas_lo; digits = 2))–$(round(thomas_hi; digits = 2)). In the 14 km trace, the two
readings are $(round(dbm_1290; digits = 1)) and $(round(dbm_1310; digits = 1)) dBm. The trace thickness and axis-reading allowance
give a ratio range of $(round(aleksic_lo; digits = 1))–$(round(aleksic_hi; digits = 1)).
These ranges describe reading the figures. Neither paper gives an experimental
uncertainty for this ratio.

With each model curve matched at 1310 nm, its 1290 nm prediction is
$(round(thomas_ratio / thomas_model_ratio; digits = 1)) times the measured photon count
in the 25 km experiment and $(round(aleksic_ratio / aleksic_model_ratio; digits = 1))
times the measured optical power in the 14 km experiment.
""")

# ╔═╡ c931128c-069a-4290-b669-c5e6fea45acc
md"""
Normalizing at 1310 nm cancels a common efficiency. Fiber loss,
filter transmission, detector response, and the proportion of cross-polarized light
can still vary with wavelength. Fig. 4 gives no separate background trace for the
14 km measurement. An independent gain measurement near 39 THz would help distinguish
a material response from these receiver and propagation effects.

## What the example shows

Moving the quantum channel to the anti-Stokes side reduces the thermal population
available for scattering. Collecting that light at the far end or the launch end weights
each scattering point differently. Converting the resulting photon flux into a count
rate requires the power launched into each spool, the receiver passband, and the
transmission and polarization accepted by the detector.

[How to compute nonlinear scattering](@ref how-to-compute-nonlinear-scattering) covers each
call used here.
"""

# ╔═╡ 73289fbd-a1a0-4a48-9e7d-74b9d62b2656
begin
    # Draw every figure without opening a window, whatever the shell sets.
    include(joinpath(@__DIR__, "..", "..", "..", "publications", "tools", "headless.jl"))
    import Pkg
    # The documentation environment of this copy of Bifrost's repository. Activating it
    # turns off Pluto's own package manager.
    Pkg.activate(joinpath(@__DIR__, "..", ".."))
    Pkg.instantiate()
    using Bifrost
    using DelimitedFiles: readdlm
    using Plots
    using PlutoUI
    using Distributions
    using MonteCarloMeasurements: pmean, pstd
    gr()
    nothing
end

# ╔═╡ Cell order:
# ╟─5ce0b547-9047-43f0-bbb3-9187d4e8915c
# ╟─dc0d39e3-e0c2-4ecc-8dd5-8d34a84eb623
# ╠═9c75568e-0e39-487c-9e5b-69dc3e0cbe04
# ╟─c7ee2510-626f-48f9-8165-ee956999f695
# ╟─517f90d8-7a3b-41e0-b230-5c80817f55a3
# ╠═7e498689-1483-4484-a5d2-87efb25e8643
# ╠═172f4f12-51d6-48fd-a1d6-081eb2d93ab7
# ╟─6e8cf950-be5b-4cb8-98ff-80807203deee
# ╠═58011bcd-803c-4fd5-8b08-c49f7ba45339
# ╟─69d8aa8f-17bc-4ee5-90a3-42ab537e5d25
# ╠═ee55e01e-64e8-48ac-936a-a512829506ed
# ╟─1b205f0b-a099-4926-9eed-24ca51d6eab6
# ╠═3475c90a-0ff1-4a0e-98c4-41a1fa18100d
# ╟─15fd1b54-514e-4e74-a186-fe2bb7d33472
# ╠═8b89ce39-470c-4a92-bc16-83e6d40042c2
# ╟─7154f02c-9d57-42ee-8f00-2b6d24a6938c
# ╠═d7f1b1b0-73b5-490d-abe1-1c9961594b9e
# ╟─8344866d-e87a-45b3-ac84-800697b69294
# ╟─6d84d54a-ca59-4ad2-97f9-f3955d8715d7
# ╠═67bea8b9-61e6-44c6-b21d-e9913dc69e64
# ╟─99c28a71-5cd9-4577-808d-f260a0ace48f
# ╠═2b91695c-be1c-4d70-bf42-05d783738f9f
# ╟─05c1edc8-fe47-40f8-9fb3-7fddda9c551a
# ╟─456f2b55-5e6a-4cea-98d4-b996e82845ee
# ╠═73d21dd3-b8fa-401c-b384-51523a1c56ef
# ╟─6080baa0-f8e1-41b0-8add-d4f9ab830c87
# ╠═c399a66f-1349-467f-8813-31003814b5e8
# ╟─1ddc572c-371d-4e12-925d-57af646f992e
# ╟─e001a860-fec6-4122-ba9c-66bb5f7fd4fa
# ╠═764e084e-4645-4198-b74c-2b5055a5ffc1
# ╟─c9808cc5-ea88-42e5-b588-7fb1f16b64f8
# ╟─fc1c41aa-d85c-4279-8f9a-5beee4c6eb71
# ╟─e34d09df-14d4-4235-b885-56fa825e82b7
# ╟─84de6ab0-a807-4f86-8fd7-3e1fc21811ff
# ╟─c931128c-069a-4290-b669-c5e6fea45acc
# ╟─73289fbd-a1a0-4a48-9e7d-74b9d62b2656
