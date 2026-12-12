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

for a pump weak enough not to be depleted. The pump loses power along the fiber, so the
length that counts is the effective length ``L_\mathrm{eff} = (1 - e^{-\alpha L})/\alpha``,
with ``\alpha`` the power attenuation coefficient of the fiber at the pump wavelength and
``L`` the fiber length. This length counts the loss of the pump alone, not the loss of the
scattered light on its way to the end of the fiber, so for co-propagation it gives an upper
bound on the noise, the further above it the larger the loss of the quantum channel.
[`nl_intensity`](@ref) returns ``10\log_{10}(S/P_\mathrm{pump})``,
in dBc/Hz.

Bifrost offers three Raman response models. The default, `:bw`, a single damped
oscillator, gives a number at any offset; from 20 THz to 40 THz it lies between 0.2 dB
below and 6 dB above `:hc`, described next. The model of many vibrational modes
[bibkey:hollenbeck2002a](@cite), selected as `model = :hc`, extends to 40 THz, which is
the reach a pair of O-band and C-band channels needs. The tabulated response,
`:tabulated`, ends at 30 THz, but from 24 THz it lies far below the other two, and from
25 THz its gain is zero or negligible, without an error. Each of these two refuses an
offset beyond its end with an error. At 297.15 K, the thermal occupation falls by a large
factor between the Raman peak and the offsets of an O-band channel:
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
    attenuation_1_m = smf28_attenuation(pump_wavelength_m)
    L_eff_m = -expm1(-attenuation_1_m * length_m) / attenuation_1_m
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
a spectrum that `plot` draws with the offset in terahertz. The sweep stops at 39 THz of
anti-Stokes offset, inside the 40 THz reach of the model, and its grid avoids zero offset,
where the gain vanishes.
"""

# ╔═╡ 67bea8b9-61e6-44c6-b21d-e9913dc69e64
begin
    offsets_Hz = collect(range(-39e12, 20e12; length = 118))
    spectrum = nl_intensity(
        :raman, fiber, f_pump_Hz, offsets_Hz, :forward, length_m, intensity_W_m2;
        model = :hc
    )
    plot(spectrum; title = "Pump at $(pump_wavelength_nm) nm", legend = false)
end

# ╔═╡ 99c28a71-5cd9-4577-808d-f260a0ace48f
md"""
The curve is near -183 dBc/Hz close to the pump and peaks near -180 dBc/Hz on the Stokes
side, at the Raman gain maximum. On the anti-Stokes side it falls, with the structure of
several vibrational modes, to about -225 dBc/Hz at 39 THz, because the gain and the
thermal occupation ``n_\mathrm{th}`` both shrink with offset. The rate in a 50 GHz band
follows from these densities as above. Compare five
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
The two channels on the Stokes side of the pump, at 1600 nm and 1625 nm, receive the most
noise, and the channel at 1490 nm, close to the pump on the anti-Stokes side, receives
about a quarter to a third as much. The O-band channels receive hundreds to thousands of
times less,
which agrees with the reason given by the experimenters for using the O-band: anti-Stokes
scattering and a weak Raman gain at a large offset [bibkey:thomas2024a](@cite). The price
is the higher attenuation of the O-band, a difference of a few decibels over this span,
which is small beside the difference in noise.

Offsets beyond 40 THz are outside the `:hc` model. A channel at 1280 nm, whose offset from a
1550 nm pump is 41 THz, is refused by `nl_intensity` with an error rather than given a
small number. The default model, `:bw`, gives a number there without an error, though
no model with a stated range covers that offset. Pump
wavelengths above 1600 nm are rejected, because the Kerr coefficient of silica that enters
the gain is defined to 1600 nm, and the
attenuation fit ends at 1700 nm. The control stops at 1575 nm so that the 1310 nm and 1330
nm candidates stay inside the 40 THz reach.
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

One experiment sent a 400 Gbit/s signal at 1547.32 nm beside 1290 nm photons over two
spools of SMF-28 ULL fiber: 15.2 km with the photons co-propagating, and 15.0 km with the
photons counter-propagating. It filtered the photons with a 60 pm band, counted them with
detectors of more than 90% efficiency [bibkey:thomas2024a](@cite). The photons of both
spools meet at a 50:50 coupler, and a polarizing beam splitter stands before each of its
two detectors. The noise rates at the two detectors grow linearly with launch power, at
79.0 and 97.9 counts per second per milliwatt; the authors attribute the difference to
unequal efficiencies after the coupler. The polarizing elements roughly halve the noise
rate, they say, because the noise is unpolarized. Each detector therefore receives a
quarter of the noise that the two spools deliver together. The classical signal crosses the
co-propagating spool first and then bypasses the measurement node, with 1.2 dB of loss,
before it enters the counter-propagating spool, so that spool carries less of it. Bifrost
evaluates the two geometries, with `:forward` for co-propagation and `:back` for
counter-propagation, for 1 mW launched, scales the second by the loss in front of it, and
compares a quarter of their sum with the mean of the two detectors. The band of
60 pm at 1290 nm is ``c\,\Delta\lambda/\lambda^2``.
"""

# ╔═╡ c399a66f-1349-467f-8813-31003814b5e8
begin
    fiber_lengths_m = [15.2e3, 15.0e3]
    directions = [:forward, :back]
    measured_counts_s_mW = [79.0, 97.9]
    predicted_photons_s_mW = map(eachindex(fiber_lengths_m)) do i
        path_i = PathModel()
        straight!(path_i; length = fiber_lengths_m[i])
        fiber_i = solve(FiberModel(path_i; cross_section = SMF28(), T_ref_K = 297.15))
        f_p_Hz = u.c / 1547.32e-9
        f_q_Hz = u.c / 1290e-9
        band_Hz = u.c * 60e-12 / 1290e-9^2
        I_W_m2 = 1e-3 / mode_area_eff(fiber_i.cross_section, 1547.32e-9, 297.15)
        Δf_Hz = f_p_Hz - f_q_Hz
        dBc = nl_intensity(
            :raman, fiber_i, f_p_Hz, Δf_Hz, directions[i], fiber_lengths_m[i], I_W_m2;
            model = :hc, channel = (Δf_Hz - band_Hz / 2, Δf_Hz + band_Hz / 2)
        )
        1e-3 * 10^(dBc / 10) / (u.ħ * 2π * f_q_Hz)
    end
    # the first spool's share of 4.9 dB over 30.2 km, then the 1.2 dB bypass
    loss_before_second_spool_dB = 4.9 * 15.2 / 30.2 + 1.2
    predicted_photons_s_mW[2] *= 10^(-loss_before_second_spool_dB / 10)
    predicted_per_detector = sum(predicted_photons_s_mW) / 4  # coupler, then polarizer
    measured_per_detector = sum(measured_counts_s_mW) / 2
    Text("""
    direction: $directions
    predicted from each spool, photons per second per mW: \
    $(round.(predicted_photons_s_mW; sigdigits = 3))
    predicted at each detector: $(round(predicted_per_detector; sigdigits = 3))
    measured at the two detectors, counts per second per mW: $measured_counts_s_mW
    ratio of prediction to their mean: \
    $(round(predicted_per_detector / measured_per_detector; sigdigits = 2))
    """)
end

# ╔═╡ 1ddc572c-371d-4e12-925d-57af646f992e
md"""
Bifrost's prediction lies above the measurement by about a factor of eight. Detectors of
more than 90% efficiency account for at most a factor of 1.1, so most of the gap remains.
The co-propagating prediction also omits the loss of the 1290 nm light on its way out of
the spool, as the section on the noise says, which would lower it further. The experiment's
fiber loses 4.9 dB over 30.2 km
at 1547.32 nm, less than the 6.1 dB of the attenuation fit that Bifrost uses for SMF-28, so
the difference in loss widens the gap rather than closing it. (TODO: the remaining factor
of roughly ten between the prediction and these measured rates, at offsets near 39 THz, has
no traced cause; the Hollenbeck and Cantrell tail at that offset, and the insertion losses
of the experiment, which this page does not know, are both candidates.) A design that
takes its noise from Bifrost at such an offset is therefore conservative for this
measurement.

Bifrost predicts less noise from the counter-propagating fiber than from the
co-propagating one. The measurement cannot test that ordering, since each detector
receives the noise of both. (TODO: Bifrost's co-propagating effective length uses the loss
of the pump alone,
while the counter-propagating one uses the loss of the pump and of the scattered light, so
Bifrost predicts less noise from the counter-propagating fiber; whether the co-propagating
expression should also include the loss of the scattered light on its way to the receiver is
for the maintainers to decide. The authors attribute their own difference to unequal
efficiencies after a coupler, not to the fiber.)

One ratio, which cancels the factors that the page does not know, is also published. For a
1550 nm pump over 25 km of SMF-28, the O-band channels below 1290 nm have roughly an order
of magnitude less noise than 1310 nm [bibkey:thomas2023a](@cite). Bifrost gives the ratio
between 1290 nm and 1310 nm directly.
"""

# ╔═╡ 764e084e-4645-4198-b74c-2b5055a5ffc1
begin
    quantum_pair_wavelengths_m = [1290e-9, 1310e-9]
    pair_noise_dBc_Hz = map(quantum_pair_wavelengths_m) do λ_m
        f_p_Hz = u.c / 1550e-9
        I_W_m2 = 1e-3 / mode_area_eff(fiber.cross_section, 1550e-9, T_ref_K)
        nl_intensity(
            :raman, fiber, f_p_Hz, f_p_Hz - u.c / λ_m, :forward, length_m, I_W_m2;
            model = :hc
        )
    end
    pair_difference_dB = pair_noise_dBc_Hz[1] - pair_noise_dBc_Hz[2]
    Text("1290 nm minus 1310 nm, dBc/Hz: $(round(pair_difference_dB; digits = 1))")
end

# ╔═╡ c931128c-069a-4290-b669-c5e6fea45acc
md"""
Bifrost gives a reduction of about 5.4 dB, a factor of about 3.5, where the experiment
reports
roughly a factor of ten. The two agree on the direction, and on a placement near or below
1290 nm being quieter than 1310 nm, but not on the size of the effect. The paper attributes
the structure of its measured spectrum to several vibrational modes, including a weak one
near 48 THz that lies beyond the reach of the model [bibkey:thomas2023a](@cite).

## What the example shows

Place a quantum channel on the anti-Stokes side of the classical channel and far from it,
because the thermal occupation suppresses its noise, and the Raman gain is smaller there.
Bifrost computes this ordering, with noise differences of tens of decibels between the
C-band and the O-band, and its absolute numbers at offsets near 39 THz lie above the
published rates that this page checks, so they bound the noise from above for those cases.
Stay inside the pump wavelengths and offsets given above, where `nl_intensity` is defined.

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
# ╠═764e084e-4645-4198-b74c-2b5055a5ffc1
# ╟─c931128c-069a-4290-b669-c5e6fea45acc
# ╟─73289fbd-a1a0-4a48-9e7d-74b9d62b2656
