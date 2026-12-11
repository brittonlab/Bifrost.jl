# Polarization-resolved Raman and Brillouin scattering at a receiver.
#
# Run from the repository root:
#
#     julia --project=docs docs/examples/polarized_scattering.jl
#
# A 1 mW pump at 1550 nm enters 10.01 km of SMF-28 whose core is slightly elliptical, with
# its axes at 22.5° to H and V, so the fiber is birefringent. The pump is linearly
# polarized at 30° to H. The script reports
# (1) the local Raman gains, (2) the scattered noise behind H and V analyzers at either
# end of the fiber, (3) the gain and polarization pulling of a seeded Brillouin Stokes
# wave, (4) the noise left after the receiver compensates the fiber for a quantum signal,
# and (5) the Raman depolarization ratio beside published values. Every input is
# Bifrost's own model; step 5 quotes published values only to compare.

using Bifrost
using LinearAlgebra
using Printf

λ_m = 1550e-9
f_Hz = u.c / λ_m
T_ref_K = 297.15
H = PolarizationMath.Canonical.H()
V = PolarizationMath.Canonical.V()
D = PolarizationMath.Canonical.D()

# ── 1. The local gain operators ─────────────────────────────────────────────
# For a horizontally polarized pump the diagonal of the Raman operator holds the
# copolarized and cross-polarized gains of the Lin-Agrawal response.
cross_section = SMF28(ellipticity_axis_ratio = 1.002, ellipticity_axis_angle = π / 8)
println("1. Raman gain for an H pump, W⁻¹km⁻¹")
for offset_Hz in (1e12, 3e12, 13.2e12)
    K = nl_gain_matrix(:raman, cross_section, f_Hz, offset_Hz, :forward, H)
    g_parallel, g_perp = real(K[1, 1]), real(K[2, 2])
    @printf("   %5.1f THz  parallel %.4f  perpendicular %.4f  ratio %.3f\n",
            offset_Hz / 1e12, 1e3 * g_parallel, 1e3 * g_perp, g_perp / g_parallel)
end

# ── The fiber and the pump ──────────────────────────────────────────────────
path = PathModel()
straight!(path; length = 10.01e3)
labframe!(path)
model = FiberModel(path; cross_section, T_ref_K)
fiber = solve(model)

pump = JonesVector([cosd(30), sind(30)])
area_m2 = mode_area_eff(cross_section, λ_m, T_ref_K)
intensity_W_per_m2 = 1e-3 / area_m2

# ── 2. Spontaneous scattering at the receivers ──────────────────────────────
# A quantum channel 3 THz below the pump, 100 GHz wide, collects forward Raman light at
# the far end and backward Raman light at the launch end. A 50 GHz channel centred on the
# Brillouin shift collects backward Brillouin light.
raman_channel_Hz = (2.95e12, 3.05e12)
νB_Hz = brillouin_freq_shift(cross_section, λ_m, T_ref_K)
brillouin_channel_Hz = (νB_Hz - 25e9, νB_Hz + 25e9)
raman_forward = nl_coherency(:raman, fiber, f_Hz, 0.0, :forward, intensity_W_per_m2;
                             pump, channel = raman_channel_Hz)
raman_back = nl_coherency(:raman, fiber, f_Hz, 0.0, :back, intensity_W_per_m2;
                          pump, channel = raman_channel_Hz)
brillouin_back = nl_coherency(:brillouin, fiber, f_Hz, 0.0, :back, intensity_W_per_m2;
                              pump, channel = brillouin_channel_Hz)
println("\n2. Scattered power in the channel, pump at 30° to H")
for (label, received) in (("Raman, forward", raman_forward),
                          ("Raman, backward", raman_back),
                          ("Brillouin, backward", brillouin_back))
    @printf("   %-20s port %-5s  H %.3e W  V %.3e W  total %.3e W  DOP %.3f\n",
            label, received.port, received.analyzers.H, received.analyzers.V,
            received.power, dop(received.coherency))
end

# ── 3. Seeded Brillouin gain and polarization pulling ───────────────────────
# A weak Stokes wave on the Brillouin resonance, entering at the far end, is amplified as
# it travels back to the launch end. The principal gains, and the states that see them,
# need no seed. A seed in another state, here D, comes out pulled toward the
# maximum-gain output state as the pump power grows: the cosine of the angle between the
# two on the Poincaré sphere approaches one.
println("\n3. Backward SBS on resonance, seed D at the far end")
for power_W in (0.1e-3, 0.5e-3, 1e-3, 2e-3)
    transfer = nl_gain_transfer(:brillouin, fiber, f_Hz, νB_Hz, :back, power_W / area_m2;
                                pump)
    seed_out = stokes(transfer.transfer * D)
    target = stokes(transfer.output_max)
    alignment = dot(seed_out[2:4], target[2:4]) / seed_out[1]
    @printf("   %.1f mW  gains %5.2f dB and %5.2f dB  cosine to the max-gain state %+.3f\n",
            1e3 * power_W, 10log10(transfer.gain_max), 10log10(transfer.gain_min),
            alignment)
end

# ── 4. Ideal compensation at the receiver ───────────────────────────────────
# A quantum signal in the Raman channel, launched H with the pump, reaches the far end in
# the state J·H. A receiver that applies U = J† returns the signal to H, and the same U
# acts on the forward Raman noise collected in the channel. Along these fixed birefringence
# axes the noise keeps only its polarization along the axes' Stokes direction, about which
# U turns, so compensation moves the signal while barely changing the noise's H and V
# shares.
λ_signal_m = u.c / (f_Hz - 3e12)
J = solve(PropagationProblem(fiber, λ_signal_m; quantities = (:J,))).J
fiber_jones = JonesMatrix(J)
U = JonesMatrix(J')
signal = U * (fiber_jones * H)
noise = coherency(raman_forward.coherency, U)
println("\n4. At the far end, before and after compensation")
before = fiber_jones * H
@printf("   signal before  H %.6f  V %.6f  (fractions of the signal)\n",
        abs2(before[1]), abs2(before[2]))
@printf("   signal after   H %.6f  V %.1e\n", abs2(signal[1]), abs2(signal[2]))
@printf("   noise before   H %.3e W  V %.3e W\n",
        raman_forward.analyzers.H, raman_forward.analyzers.V)
@printf("   noise after    H %.3e W  V %.3e W\n",
        analyzer_power(noise, H), analyzer_power(noise, V))

# ── 5. Raman depolarization beside published values ─────────────────────────
# bibkey:mandelbaum2006a measured g⊥/g∥ = 0.30 ± 0.05 below 1 THz and less than 0.05 near
# the 13 THz peak. bibkey:li2005a fitted R_g = aΩ + bΩ² + cΩ³, with Ω in THz, to the co-
# and cross-polarized gain it measured below 1 THz (Fig. 7 caption).
li_ratio(Ω) = (0.021Ω + 0.0020Ω^2 + 0.029Ω^3) / (0.019Ω + 0.0043Ω^2 + 0.045Ω^3)
println("\n5. Depolarization ratio g⊥/g∥")
println("   offset   Bifrost   Mandelbaum range  Li fit (both signs)")
for offset_THz in (0.5, 0.76, 1.0, 2.0, 13.2)
    K = nl_gain_matrix(:raman, cross_section, f_Hz, offset_THz * 1e12, :forward, H)
    # The first fiber ratio in Fig. 4 is at about 0.74 THz.
    measured = 0.74 <= offset_THz <= 1 ? "0.30 ± 0.05" : (offset_THz > 13 ? "< 0.05" : "")
    li = if offset_THz <= 1
        low, high = minmax(li_ratio(offset_THz), li_ratio(-offset_THz))
        @sprintf("%.2f–%.2f", low, high)
    else
        ""
    end
    @printf("   %5.2f    %.3f     %-16s  %s\n", offset_THz, real(K[2, 2]) / real(K[1, 1]),
            measured, li)
end
