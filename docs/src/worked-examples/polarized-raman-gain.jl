### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# ╔═╡ c24d518e-5dc6-4bc4-a32f-d1417741f297
md"""
# [Raman gain for parallel and perpendicular light](@id worked-polarized-raman)

How much Raman gain does a probe see when its polarization is turned through 90°?
Mandelbaum and colleagues launched a 1459 nm pump along a principal axis of 10 m of
polarization-maintaining fiber. They sent a longer-wavelength probe from the opposite
end and measured its gain parallel and perpendicular to the pump. Figure 3 reports both
on one relative scale [bibkey:mandelbaum2006a](@cite).

Compare those measurements with the Lin–Agrawal response [bibkey:lin2006a](@cite).
For a horizontally polarized pump, the two diagonal entries of
[`nl_gain_matrix`](@ref) give the parallel and perpendicular gains. The frequency shift
is positive for this Stokes probe. The model covers shifts up to 15 THz.
"""

# ╔═╡ 63390ff0-0a9a-4c39-96b6-69ebb335979e
begin
    pump_Hz = u.c / 1459e-9
    pump = PolarizationMath.Canonical.H()
    cross_section = SMF28()
    function gains_at(shift_THz)
        K = nl_gain_matrix(:raman, cross_section, pump_Hz, shift_THz * 1e12, :back, pump;
                           model = :la)
        return (; parallel = real(K[1, 1]), perpendicular = real(K[2, 2]))
    end
    shifts_THz = 0:0.025:15
    gains = gains_at.(shifts_THz)
    model_peak = maximum(g -> g.parallel, gains)
    nothing
end

# ╔═╡ 71d70841-731b-4d1f-81eb-546aef359a7e
md"""
Divide both modeled gains by the same modeled parallel peak. This keeps the
perpendicular-to-parallel gain ratio intact. The SMF-28 cross section supplies a common
gain factor that cancels in this normalization. The measurement used a PANDA fiber
with an estimated 2.4 mol% germania in the core and gives no absolute gain calibration.
The markers below retain the common normalization of the two published curves.
"""

# ╔═╡ ef0c45b0-ee41-48fd-b069-305f11aac070
let
    parallel = plot(shifts_THz, [g.parallel / model_peak for g in gains];
                    title = "Parallel to the pump", color = :steelblue,
                    label = "Bifrost · Lin–Agrawal")
    scatter!(parallel, first.(parallel_points), last.(parallel_points);
             color = :black, markershape = :circle, markersize = 3, markerstrokewidth = 0,
             label = "Mandelbaum · Fig. 3")
    perpendicular = plot(shifts_THz, [g.perpendicular / model_peak for g in gains];
                         title = "Perpendicular to the pump", xlabel = "Stokes shift (THz)",
                         color = :steelblue,
                         label = false)
    scatter!(perpendicular, first.(perpendicular_points), last.(perpendicular_points);
             color = :black, markershape = :utriangle, markersize = 3, markerstrokewidth = 0,
             label = false)
    plot(parallel, perpendicular; layout = (2, 1), link = :x, xlims = (0, 17),
         xticks = 0:2:16, ylabel = "Relative gain",
         legend = :topleft, size = (690, 560), linewidth = 2,
         left_margin = 5Plots.mm, bottom_margin = 3Plots.mm)
end

# ╔═╡ d867efd3-2a61-47aa-960b-87a9aaa7600c
md"""
The panels use different vertical ranges. The broad perpendicular band peaks near
3 THz at about 0.056 of the parallel peak in the measurement and 0.060 in the model.
Near 13.2 THz the perpendicular gain reads about 0.027, while Bifrost gives 0.046.
Symbols beyond 15 THz show measurements outside the model range.

The points are readings of the 126 circles and 122 triangles in Fig. 3. Two pixels
span about 0.04 THz horizontally and 0.004 in relative gain vertically. This estimates
the precision of reading the figure. The paper gives no error bars for Fig. 3.

## What happens below 1 THz?

The depolarization ratio, perpendicular gain divided by parallel gain, is especially
sensitive to differences between the two curves. In the inset of Fig. 4 the lowest
measured fiber point is near 0.74 THz, with a ratio of about 0.30 and a one-standard-deviation error bar of
about 0.02 [bibkey:mandelbaum2006a](@cite). The authors summarize their low-frequency
fiber results as 0.30 ± 0.05. Li and colleagues inferred larger ratios from spontaneous
photon counts in dispersion-shifted fiber. Their Fig. 7 fits give 0.90–0.97 at a shift
magnitude of 0.5 THz, depending on the sign of the shift [bibkey:li2005a](@cite).
"""

# ╔═╡ e99c217e-1fa3-40fe-b556-f5cb512a3719
let
    function ratio(shift)
        g = gains_at(shift)
        return g.perpendicular / g.parallel
    end
    Markdown.parse("""
    At the first Mandelbaum point Bifrost gives **$(round(ratio(0.735); digits = 3))**.
    At 0.5 THz it gives **$(round(ratio(0.5); digits = 3))**, below the frequencies
    with a measured ratio in Mandelbaum's fiber. Near the Raman gain peak, at 13.2 THz,
    Bifrost gives **$(round(ratio(13.2); digits = 3))**, within the reported bound of
    0.05. At small shifts, using the model to predict cross-polarized gain would
    underestimate the fraction measured in these experiments.
    """)
end

# ╔═╡ e390f235-ad9d-458a-a8d8-f1ece5012933
begin
    # Figure 3 of bibkey:mandelbaum2006a. Each pair is (Stokes shift in THz, relative gain).
    parallel_points = [
        (0.156, 0.0179), (0.288, 0.0262), (0.440, 0.0303), (0.593, 0.0405),
        (0.735, 0.0467), (0.867, 0.0631), (0.999, 0.0796), (1.141, 0.0960),
        (1.284, 0.1125), (1.406, 0.1227), (1.548, 0.1289), (1.690, 0.1412),
        (1.822, 0.1536), (1.975, 0.1566), (2.117, 0.1638), (2.249, 0.1720),
        (2.371, 0.1782), (2.503, 0.1926), (2.645, 0.1988), (2.788, 0.2070),
        (2.930, 0.2131), (3.072, 0.2214), (3.194, 0.2172), (3.336, 0.2296),
        (3.458, 0.2296), (3.601, 0.2316), (3.743, 0.2368), (3.885, 0.2398),
        (4.017, 0.2460), (4.170, 0.2522), (4.302, 0.2481), (4.434, 0.2594),
        (4.576, 0.2624), (4.708, 0.2686), (4.840, 0.2624), (4.962, 0.2686),
        (5.084, 0.2789), (5.226, 0.2727), (5.369, 0.2851), (5.501, 0.2933),
        (5.653, 0.2994), (5.775, 0.3128), (5.907, 0.3097), (6.029, 0.3282),
        (6.161, 0.3323), (6.303, 0.3405), (6.446, 0.3436), (6.568, 0.3652),
        (6.710, 0.3559), (6.822, 0.3755), (6.954, 0.3816), (7.096, 0.3898),
        (7.228, 0.3960), (7.360, 0.3960), (7.492, 0.4022), (7.614, 0.4186),
        (7.746, 0.4320), (7.889, 0.4433), (8.000, 0.4474), (8.143, 0.4679),
        (8.275, 0.4813), (8.387, 0.4967), (8.519, 0.4844), (8.661, 0.5018),
        (8.793, 0.5234), (8.915, 0.5337), (9.047, 0.5378), (9.189, 0.5604),
        (9.291, 0.5768), (9.423, 0.6015), (9.555, 0.6128), (9.677, 0.6343),
        (9.819, 0.6467), (9.951, 0.6528), (10.053, 0.6795), (10.195, 0.6878),
        (10.327, 0.7155), (10.449, 0.7093), (10.581, 0.7268), (10.714, 0.7381),
        (10.815, 0.7628), (10.957, 0.7987), (11.069, 0.8008), (11.222, 0.7987),
        (11.354, 0.8275), (11.465, 0.8439), (11.598, 0.8706), (11.699, 0.9035),
        (11.831, 0.8850), (11.953, 0.9117), (12.085, 0.8932), (12.228, 0.9405),
        (12.339, 0.9682), (12.471, 0.9508), (12.583, 0.9456), (12.715, 0.9960),
        (12.847, 0.9960), (12.969, 1.0001), (13.071, 0.9980), (13.213, 0.9590),
        (13.315, 0.9734), (13.457, 0.9508), (13.569, 0.9590), (13.701, 0.9292),
        (13.823, 0.9405), (13.945, 0.9035), (14.067, 0.9035), (14.199, 0.9364),
        (14.311, 0.9261), (14.412, 0.9703), (14.555, 0.9795), (14.666, 0.9199),
        (14.798, 0.8460), (14.910, 0.8213), (15.052, 0.7823), (15.154, 0.7206),
        (15.266, 0.6128), (15.408, 0.5398), (15.510, 0.4505), (15.652, 0.3785),
        (15.754, 0.3621), (15.876, 0.3405), (16.008, 0.3323), (16.109, 0.3241),
        (16.221, 0.3148), (16.363, 0.2820),
    ]
    perpendicular_points = [
        (0.745, 0.0128), (0.877, 0.0190), (1.020, 0.0251), (1.162, 0.0272),
        (1.294, 0.0334), (1.426, 0.0354), (1.568, 0.0395), (1.710, 0.0416),
        (1.843, 0.0457), (1.975, 0.0436), (2.117, 0.0477), (2.249, 0.0477),
        (2.401, 0.0498), (2.534, 0.0539), (2.655, 0.0539), (2.798, 0.0539),
        (2.940, 0.0539), (3.082, 0.0560), (3.214, 0.0518), (3.346, 0.0560),
        (3.489, 0.0539), (3.631, 0.0539), (3.753, 0.0539), (3.895, 0.0539),
        (4.037, 0.0539), (4.170, 0.0498), (4.312, 0.0498), (4.454, 0.0498),
        (4.586, 0.0477), (4.718, 0.0477), (4.861, 0.0457), (4.962, 0.0436),
        (5.104, 0.0436), (5.237, 0.0457), (5.379, 0.0416), (5.511, 0.0416),
        (5.653, 0.0416), (5.795, 0.0416), (5.927, 0.0416), (6.039, 0.0416),
        (6.182, 0.0416), (6.314, 0.0416), (6.446, 0.0416), (6.588, 0.0416),
        (6.720, 0.0416), (6.832, 0.0416), (6.974, 0.0416), (7.106, 0.0416),
        (7.238, 0.0395), (7.360, 0.0395), (7.492, 0.0395), (7.635, 0.0395),
        (7.767, 0.0354), (7.899, 0.0395), (8.011, 0.0395), (8.153, 0.0395),
        (8.295, 0.0375), (8.397, 0.0395), (8.539, 0.0395), (8.671, 0.0395),
        (8.803, 0.0354), (8.915, 0.0354), (9.057, 0.0375), (9.189, 0.0354),
        (9.311, 0.0354), (9.433, 0.0354), (9.575, 0.0354), (9.677, 0.0354),
        (9.819, 0.0395), (9.962, 0.0395), (10.073, 0.0354), (10.205, 0.0354),
        (10.348, 0.0375), (10.449, 0.0375), (10.592, 0.0354), (10.734, 0.0354),
        (10.835, 0.0354), (10.978, 0.0354), (11.090, 0.0334), (11.222, 0.0354),
        (11.354, 0.0334), (11.465, 0.0354), (11.608, 0.0334), (11.709, 0.0354),
        (11.852, 0.0334), (11.953, 0.0354), (12.096, 0.0334), (12.238, 0.0334),
        (12.350, 0.0334), (12.482, 0.0334), (12.593, 0.0313), (12.726, 0.0334),
        (12.847, 0.0334), (12.969, 0.0292), (13.091, 0.0313), (13.234, 0.0272),
        (13.335, 0.0272), (13.477, 0.0272), (13.579, 0.0272), (13.711, 0.0251),
        (13.823, 0.0251), (13.965, 0.0251), (14.067, 0.0251), (14.209, 0.0251),
        (14.331, 0.0190), (14.433, 0.0231), (14.575, 0.0190), (14.677, 0.0190),
        (14.819, 0.0190), (14.920, 0.0190), (15.063, 0.0169), (15.164, 0.0169),
        (15.286, 0.0128), (15.408, 0.0128), (15.530, 0.0108), (15.672, 0.0108),
        (15.774, 0.0108), (15.886, 0.0108), (16.018, 0.0108), (16.119, 0.0108),
        (16.241, 0.0108), (16.384, 0.0108),
    ]
    nothing
end

# ╔═╡ 9ad8059d-2458-4c0e-a2bd-0721a839cc02
begin
    # Draw every figure without opening a window, whatever the shell sets.
    include(joinpath(@__DIR__, "..", "..", "..", "publications", "tools", "headless.jl"))
    import Pkg
    Pkg.activate(joinpath(@__DIR__, "..", ".."))
    Pkg.instantiate()
    using Bifrost
    using Plots
    gr()
    nothing
end

# ╔═╡ Cell order:
# ╟─c24d518e-5dc6-4bc4-a32f-d1417741f297
# ╠═63390ff0-0a9a-4c39-96b6-69ebb335979e
# ╟─71d70841-731b-4d1f-81eb-546aef359a7e
# ╟─ef0c45b0-ee41-48fd-b069-305f11aac070
# ╟─d867efd3-2a61-47aa-960b-87a9aaa7600c
# ╟─e99c217e-1fa3-40fe-b556-f5cb512a3719
# ╟─e390f235-ad9d-458a-a8d8-f1ece5012933
# ╟─9ad8059d-2458-4c0e-a2bd-0721a839cc02
