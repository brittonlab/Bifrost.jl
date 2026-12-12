### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# ╔═╡ 006cafa7-5d6f-430a-a11e-6cafb86e1821
md"""
# [How far does twisting a fiber rotate the polarization?](@id worked-twist)

Clamp one end of a fiber, turn the other end, and the polarization of the light it
carries turns as well. The rotation per unit length of twist is the number a
twist-based polarization controller, or a sensor that reads twist from polarization,
must be calibrated against. This page predicts that number from the properties of the
glass, computes it with Bifrost, and compares the two.

Twisting a fiber has two effects on polarization.

1. **The core's axes turn.** If the core is not circular, its fast and slow axes are
   dragged around with the glass as one moves along the fiber.
2. **The glass becomes circularly birefringent.** The shear strain of the twist is a
   photoelastic effect, which makes the two circular polarizations propagate with
   different phase velocities [bibkey:ulrich1979a](@cite), [bibkey:tentori2012a](@cite).

A circular core has no axes to drag, so the first effect vanishes and only the second
remains. This is the cleanest case in which to calibrate the second effect, and
Bifrost's [`SMF28`](@ref) preset has a circular core unless it is given an ellipticity.
The question of the page is therefore: for a circular-core fiber of length ``L`` twisted
at the constant rate ``\tau``, through what angle does linear polarization rotate?
"""

# ╔═╡ cbaf9e5d-9978-452f-ae39-c9f60201ebc3
md"""
## The prediction

The circular birefringence ``\Delta\beta_c = \beta_{LC} - \beta_{RC}`` is the difference
between the propagation constants of left and right circular polarization. Twist at the
rate ``\tau``, in radians per meter, produces

```math
\Delta\beta_c = g\,\tau, \qquad g = \tfrac{1}{2}\,n^2\,(p_{11} - p_{12}),
```

where ``n`` is the refractive index of the core, and ``p_{11}`` and ``p_{12}`` are the
photoelastic constants of its glass. This is Eq. 19 of [bibkey:ulrich1979a](@cite) with
the sign reversed: Ulrich counts a rotation of the polarization as positive when it is
counterclockwise looking toward the source, and a positive ``\Delta\beta_c`` turns it
clockwise. Silica has ``p_{11} < p_{12}``, so ``g`` is negative.

For a circular core, the Jones matrix obeys ``dJ/ds = K J`` with the generator

```math
K = \frac{\Delta\beta_c}{2}\begin{pmatrix} 0 & 1 \\ -1 & 0 \end{pmatrix}.
```

This is a rotation generator, so over a length ``L`` the Jones matrix is a rotation by
``\theta = \Delta\beta_c L / 2 = g\,\tau L / 2``. Acting on horizontal polarization
``(1, 0)``, it gives ``(\cos\theta, -\sin\theta)``, a linear polarization whose azimuth,
measured from horizontal toward vertical, is

```math
\alpha = -\,\frac{g\,\tau\,L}{2}.
```

Because ``g < 0``, a right-handed twist (``\tau > 0``) turns the azimuth toward vertical,
which is the l-rotatory sense. Read ``g`` from the material layer, at a wavelength and a
temperature where Bifrost's germania-doped glass is valid (1.3 to 1.7 µm and 200 to
325 K).
"""

# ╔═╡ 03267d8b-8cef-497e-b5d5-02ec62bd749f
begin
    wavelength_m = 1550e-9
    T_ref_K = 297.15
    length_m = 5.0
    cross_section = SMF28()
    core_index = refractive_index(cross_section.core_material, wavelength_m, T_ref_K)
    p11, p12 = photoelastic_constants(cross_section.core_material, T_ref_K)
    g = core_index^2 * (p11 - p12) / 2
end

# ╔═╡ 94c9ed2c-08f1-47fa-8c2f-ee40b015ec4a
md"""
## Bifrost's answer for one twist rate

Bifrost describes a fiber in three steps. First, author the route of the fiber as a
[`PathModel`](@ref), which starts at the origin of the lab heading along ``+x``, and
append to it with [`straight!`](@ref), whose `twist` is the constant twist rate of that
segment in radians per meter. Then bind the path to a cross section with
[`FiberModel`](@ref), and realize it with [`solve`](@ref solve(::FiberModel)).
Finally, solve a [`PropagationProblem`](@ref) for the fiber at one wavelength.

The Jones matrix is reported in the lab basis, where horizontal is ``+y`` and vertical is
``+z`` at both ends of the fiber. [`labframe!`](@ref) as the last segment adds the
connector that routes the fiber to the lab output port. Giving it a `point` on the
fiber's own line, a distance `length_m` along ``+x``, makes that connector zero-length.
"""

# ╔═╡ b7a47588-b20e-4a5f-a7c6-956f9ce188da
begin
    twist_rad_per_m = 3.0
    path = PathModel()
    straight!(path; length = length_m, twist = twist_rad_per_m)
    labframe!(path; point = (length_m, 0.0, 0.0))
    model = FiberModel(path; cross_section = cross_section, T_ref_K = T_ref_K)
    fiber = solve(model)
    problem = PropagationProblem(fiber, wavelength_m; quantities = (:J,))
    solution = solve(problem)
    nothing
end

# ╔═╡ 9305c7f4-a11d-4cfa-b147-b02378ec374c
md"""
Send horizontal polarization, [`Canonical.H()`](@ref), through the Jones matrix
`solution.J`, and read the azimuth of the output with
[`azimuth_ellipticity`](@ref). The first number below is Bifrost's azimuth in degrees;
the second is the prediction ``-g\tau L/2`` of the previous section.
"""

# ╔═╡ c1052e64-d91c-475e-b824-7b00d85a571b
begin
    output_state = solution.J * Canonical.H()
    azimuth_deg = rad2deg(azimuth_ellipticity(output_state).azimuth)
    predicted_deg = rad2deg(-g * twist_rad_per_m * length_m / 2)
    (round(azimuth_deg; digits = 3), round(predicted_deg; digits = 3))
end

# ╔═╡ f74a9b32-9552-4a5c-a7e7-7289a0906e5b
md"""
## Sweeping the twist rate

One twist rate could agree by accident. Repeat the calculation over twist rates from 0 to
8 rad/m, about 1.3 turns per meter, so that the rotation reaches nearly 180°.
"""

# ╔═╡ 79a0cdf7-7726-490b-b3c6-d551a343bd45
begin
    twist_sweep_rad_per_m = range(0.0, 8.0; length = 17)
    sweep_states = map(twist_sweep_rad_per_m) do twist_step_rad_per_m
        path = PathModel()
        straight!(path; length = length_m, twist = twist_step_rad_per_m)
        labframe!(path; point = (length_m, 0.0, 0.0))
        model = FiberModel(path; cross_section = cross_section, T_ref_K = T_ref_K)
        fiber = solve(model)
        problem = PropagationProblem(fiber, wavelength_m; quantities = (:J,))
        solution = solve(problem)
        solution.J * Canonical.H()
    end
    sweep_ellipticity_deg =
        rad2deg.(getproperty.(azimuth_ellipticity.(sweep_states), :ellipticity))
    maximum(abs.(sweep_ellipticity_deg))
end

# ╔═╡ 64e5cee6-f429-4b3f-ab96-6360124bb073
md"""
The number above is the largest ellipticity of the output over the sweep, in degrees.
It is zero to machine precision, so the output is linear at every twist rate and one
angle describes it fully.
"""

# ╔═╡ 9fbb63cc-1262-4a35-b9f9-391b12998655
md"""
## Comparing with the closed form

The azimuth is confined to ``(-90°, 90°]``, so the plot recipe with `unwrap = true`
continues it past 90° instead of folding it back. The dashed line is
``\alpha = -g\tau L/2``.
"""

# ╔═╡ 4197a47d-0211-4428-9390-7869214d4cc4
begin
    azimuth_closed_deg = rad2deg.(-g .* twist_sweep_rad_per_m .* length_m ./ 2)
    figure = plot(
        twist_sweep_rad_per_m, sweep_states, :azimuth;
        unwrap = true, seriestype = :scatter, markersize = 6, label = "Bifrost",
        coordinate_label = "mechanical twist rate (rad/m)",
        ylabel = "output azimuth (°)", legend = :topleft,
    )
    plot!(
        figure, twist_sweep_rad_per_m, azimuth_closed_deg;
        label = "closed form", linewidth = 2, linestyle = :dash,
    )
    figure
end

# ╔═╡ fb63cc0a-bbb4-468b-8ac8-c49d6b48571b
md"""
The largest difference between Bifrost's azimuth and the closed form over the sweep, in
degrees, is below. The difference is taken modulo 180°, because azimuth is defined only
to within a half turn.
"""

# ╔═╡ 934010cb-893f-46cc-94e0-f8b578c485a9
begin
    sweep_azimuth_deg =
        rad2deg.(getproperty.(azimuth_ellipticity.(sweep_states), :azimuth))
    azimuth_difference_deg =
        mod.(sweep_azimuth_deg .- azimuth_closed_deg .+ 90, 180) .- 90
    maximum(abs.(azimuth_difference_deg))
end

# ╔═╡ 9b955da0-f1cd-477c-abc4-b7a057019b41
md"""
The rotation is linear in the twist rate. Bifrost's slope agrees with the closed form to
rounding error, as it must: the closed form uses the same ``g``, but reads it from the
material constants and derives the rotation angle from the generator by hand, so the
agreement checks the propagation, the sign, and the factor of one half, not the value of
``g`` itself. Measured at 633 nm on fiber with a core of about 5 µm, the ratio of the
circular birefringence to the twist rate was ``0.13 \pm 0.01``
([bibkey:ulrich1979a](@cite), Eq. 27), smaller than the 0.16 its authors computed from the
photoelastic constants. Its authors suggest that the photoelastic constants may change
with wavelength or with the doping of the core, so the measurement may not carry over to
1550 nm. Were it to carry over, a real fiber would turn about 17% less than this page's
``g`` predicts, or 11% to 24% within the measurement's uncertainty.
"""

# ╔═╡ 8632b57d-9dcc-499f-bb67-768e9204e0df
md"""
## An uncertain twist rate

A clamp turns the fiber by a known angle only to within some tolerance. Suppose the
applied twist rate is 3.0 rad/m with a standard deviation of 0.2 rad/m. Register that
distribution in a [`ParticleGroup`](@ref) with [`newparticle!`](@ref), and draw 100
samples with [`solve`](@ref solve(::ParticleGroup)). The sampled twist rates are a
`Particles` value, which may be given as the `twist` of a segment. Solving the model for
the draw carries all 100 samples through the propagation together.
"""

# ╔═╡ ff563e62-a24b-44ec-8f28-b731d5cde2a1
begin
    group = ParticleGroup()
    newparticle!(group, "twist_rad_per_m", Normal(3.0, 0.2))
    draw, twist_draw_rad_per_m = solve(group; nsamples = 100)
    azimuth_draw_deg = let
        path = PathModel()
        straight!(path; length = length_m, twist = twist_draw_rad_per_m)
        labframe!(path; point = (length_m, 0.0, 0.0))
        model = FiberModel(path; cross_section = cross_section, T_ref_K = T_ref_K)
        fiber = solve(model; uncertainty = draw)
        problem = PropagationProblem(fiber, wavelength_m; quantities = (:J,))
        solution = solve(problem)
        state = solution.J * Canonical.H()
        rad2deg(azimuth_ellipticity(state).azimuth)
    end
end

# ╔═╡ 8d0c88ef-f7d2-4266-bfe4-0a2dd32d820a
md"""
The output azimuth is itself a `Particles` value, shown above as its mean and standard
deviation in degrees. Because the rotation is linear in the twist rate, its spread is
the twist spread times ``|g| L / 2``. The azimuth is reported between −90° and 90°, so
this holds only while every sample stays clear of ±90°; a spread across that cut is
meaningless. The two numbers below are the standard deviation of
the azimuth, and that prediction from the standard deviation of the sampled twist.
"""

# ╔═╡ 0c5d1c2e-3b52-4d2e-9a52-6a1f8f0d3c11
begin
    azimuth_spread_deg = pstd(azimuth_draw_deg)
    predicted_spread_deg = rad2deg(abs(g) * length_m / 2 * pstd(twist_draw_rad_per_m))
    (round(azimuth_spread_deg; digits = 3), round(predicted_spread_deg; digits = 3))
end

# ╔═╡ 5b7a2f68-1b0e-4a3b-8d4e-2f2b6a7c9e10
md"""
## Where the result stops holding

The result isolates one mechanism. For a core that is not circular, Bifrost also turns
the core's axes with the twist, in addition to the circular birefringence computed
here, so the output is no longer a pure rotation of linear polarization by ``-g\tau L/2``.
The model is valid for a single-mode fiber with a nearly circular core; an axis ratio of
1.01, which the other worked examples use, already makes the output elliptical and moves
its azimuth by about 33° over 5 m at 3 rad/m. The twist
must be a constant rate on each segment; vary it with consecutive segments. For why
manufacturers spin fiber during the draw, see [why fiber is spun](@ref worked-spun).
For the drift of polarization in a fiber whose twist is uncontrolled, see
[phase and polarization drift](@ref worked-drift).
"""

# ╔═╡ 2a14717a-903d-4d53-8a31-2868c432a283
md"""
## What we have made

We have predicted from the glass how far a twist rotates linear polarization, computed the
rotation with Bifrost at one twist rate and across a sweep, compared the two, and found
how an uncertain twist rate spreads the result.
[How to build a path](@ref how-to-build-a-path) covers the twist of a segment, and
[How to compute polarization observables](@ref how-to-compute-polarization-observables)
covers the output state.
"""

# ╔═╡ 2f6e4d1a-7c33-4b57-b0d9-93a4c6e5f801
begin
    # Draw every figure without opening a window, whatever the shell sets.
    include(joinpath(@__DIR__, "..", "..", "..", "publications", "tools", "headless.jl"))
    import Pkg
    # The documentation environment of this copy of Bifrost's repository. Activating it
    # turns off Pluto's own package manager.
    Pkg.activate(joinpath(@__DIR__, "..", ".."))
    Pkg.instantiate()
    using Bifrost
    using Bifrost.PolarizationMath
    using Bifrost.PolarizationMath.Canonical
    using Distributions
    using MonteCarloMeasurements: pstd
    using Plots
    gr()
    nothing
end

# ╔═╡ Cell order:
# ╟─006cafa7-5d6f-430a-a11e-6cafb86e1821
# ╟─cbaf9e5d-9978-452f-ae39-c9f60201ebc3
# ╠═03267d8b-8cef-497e-b5d5-02ec62bd749f
# ╟─94c9ed2c-08f1-47fa-8c2f-ee40b015ec4a
# ╠═b7a47588-b20e-4a5f-a7c6-956f9ce188da
# ╟─9305c7f4-a11d-4cfa-b147-b02378ec374c
# ╠═c1052e64-d91c-475e-b824-7b00d85a571b
# ╟─f74a9b32-9552-4a5c-a7e7-7289a0906e5b
# ╠═79a0cdf7-7726-490b-b3c6-d551a343bd45
# ╟─64e5cee6-f429-4b3f-ab96-6360124bb073
# ╟─9fbb63cc-1262-4a35-b9f9-391b12998655
# ╠═4197a47d-0211-4428-9390-7869214d4cc4
# ╟─fb63cc0a-bbb4-468b-8ac8-c49d6b48571b
# ╠═934010cb-893f-46cc-94e0-f8b578c485a9
# ╟─9b955da0-f1cd-477c-abc4-b7a057019b41
# ╟─8632b57d-9dcc-499f-bb67-768e9204e0df
# ╠═ff563e62-a24b-44ec-8f28-b731d5cde2a1
# ╟─8d0c88ef-f7d2-4266-bfe4-0a2dd32d820a
# ╠═0c5d1c2e-3b52-4d2e-9a52-6a1f8f0d3c11
# ╟─5b7a2f68-1b0e-4a3b-8d4e-2f2b6a7c9e10
# ╟─2a14717a-903d-4d53-8a31-2868c432a283
# ╟─2f6e4d1a-7c33-4b57-b0d9-93a4c6e5f801
