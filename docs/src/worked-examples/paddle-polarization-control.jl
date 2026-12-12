### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# ╔═╡ 03e8ca18-152b-4c7f-9447-7ed48c0f4a09
md"""
# [Steering a photon's polarization with three fiber paddles](@id worked-paddles)

A photonic qubit encoded in polarization drifts as it travels through fiber, because
bends and stress make the fiber birefringent. A fiber paddle controller compensates the
drift: three spools, each wound with a few loops of fiber, can be turned about the fiber's
axis, and the stress of the bent fiber turns each spool into an adjustable wave plate. This
page asks a question about the controller itself. A photon enters vertically polarized at
1550 nanometers, and the paddles are the only birefringent part of the path. Which output
polarizations does turning the middle paddle reach, and how closely must the spool radius
be known for the output to land where the angles say it will?

The answer takes a physical model of each coil, a path through all three paddles, and a
propagation of the polarization through that path. The page uses [`PathModel`](@ref) and
[`bend!`](@ref) to describe the coils, [`FiberModel`](@ref) and
[`solve`](@ref solve(::FiberModel)) to build the fiber, and [`PropagationProblem`](@ref)
to ask for the Jones matrix and the differential group delay. It also uses a
[`ParticleGroup`](@ref) to ask how an uncertain spool radius spreads the result. Output
polarizations are reported as Stokes parameters: ``S_1 = +1`` is horizontal (H),
``S_1 = -1`` is vertical (V), ``S_2 = +1`` or ``-1`` is diagonal (D) or antidiagonal (A),
and ``S_3 = +1`` or ``-1`` is right (R) or left (L) circular, as the
[`Bifrost.PolarizationMath`](@ref) convention table defines them. At both ends of the
fiber, Bifrost's lab frame puts H along ``+y`` and V along ``+z``.
"""

# ╔═╡ d0448f60-4915-4238-ad92-08ae0341e20e
md"""
## One coil as a wave plate

Bending squeezes one side of the glass and stretches the other, and through the photoelastic
effect the stress changes the refractive index differently for light polarized in the plane
of the bend and perpendicular to it [bibkey:ulrich1980a](@cite). A bent fiber is therefore a
linear retarder whose axes follow the bend. For a fiber of cladding radius ``r_1`` bent to
radius ``R``, the propagation constants of the two linear polarizations differ by

```math
Δβ = k_0 n_0^3 (p_{11} - p_{12}) (1 + ν) r_1^2 / (4 R^2),
```

where ``k_0 = 2π/λ`` is the vacuum wavenumber, ``n_0`` is the core index, ``p_{11}`` and
``p_{12}`` are the photoelastic constants of the glass, and ``ν`` is its Poisson ratio.
Here ``Δβ`` is the propagation constant of the polarization in the plane of the bend minus
that of the polarization perpendicular to it. For silica, ``p_{11} - p_{12}`` is negative,
so the polarization in the plane of the bend is the fast one. The
[macrobend design chart](@ref worked-macrobend) examines this term further.

A coil of ``N`` loops bends the fiber over a length ``2πRN``, so the two polarizations
acquire a phase difference ``δ = 2πRN|Δβ|``. A quarter-wave plate needs ``δ = π/2`` and a
half-wave plate needs ``δ = π``. The cell below asks Bifrost for ``Δβ`` of
[`SMF28`](@ref), a preset for standard telecom fiber, at a bend radius of 17 millimeters,
and converts it to the retardance of one loop. The function `birefringence_bending`
evaluates the expression above from the glass constants of the cross section.
"""

# ╔═╡ d64f8fe7-ff20-4a57-ad58-efa7904a7eb1
begin
    cross_section = SMF28()
    wavelength_m = 1550e-9
    radius_m = 0.017
    bend_birefringence_per_m = birefringence_bending(
        cross_section, wavelength_m, 297.15; bend_curvature_per_m = 1 / radius_m)
    retardance_per_loop_rad = abs(bend_birefringence_per_m) * 2π * radius_m
    loops_quarter_wave = (π / 2) / retardance_per_loop_rad
    println("bend birefringence: ", round(bend_birefringence_per_m; digits = 2), " rad/m")
    println("retardance per loop: ", round(rad2deg(retardance_per_loop_rad); digits = 1),
            " degrees")
    println("loops for a quarter-wave plate: ", round(loops_quarter_wave; digits = 2))
end

# ╔═╡ 084463c5-eb29-4467-9a8b-9aeda37738e3
md"""
Two loops of 17 millimeter radius come within 1 percent of a quarter-wave plate, and four
loops within 1 percent of a half-wave plate. This is why the paddles below carry 2, 4, and
2 loops. A coil whose paddle is turned to the angle ``θ`` about the fiber's axis acts as a
linear retarder with its fast axis at ``θ`` from horizontal.
"""

# ╔═╡ f74e6707-39ef-4f96-99db-2a40c1ed1511
md"""
## Three paddles in one fiber

The fiber leaves the first spool, crosses a straight 30 millimeter span to the second,
and so on, through the quarter-, half-, and quarter-wave paddles. To model it, author
the path on a [`PathModel`](@ref), one verb for each stretch of fiber: [`straight!`](@ref)
for a span, and [`bend!`](@ref) for a coil, whose `angle` is ``2π`` times its loops;
bind the path to a cross section and a reference temperature with a
[`FiberModel`](@ref), and realize the fiber with
[`solve`](@ref solve(::FiberModel)); and then ask for the Jones matrix and the differential
group delay at 1550 nanometers with a [`PropagationProblem`](@ref), and solve it with
[`solve`](@ref solve(::PropagationProblem)).

Each `axis_angle` of [`bend!`](@ref) is measured in the frame the previous bend ends in,
and that frame has already been turned by the previous bend's own `axis_angle`. A paddle at
the angle ``θ_2`` after one at ``θ_1`` therefore takes `axis_angle = θ_2 - θ_1`, and the
first paddle takes its angle directly. The path below has the paddles at 90, 67.5, and 45
degrees.

Whole loops close on themselves, so after the four 30 millimeter spans the fiber ends
0.12 meters from where it started, heading the same way. [`labframe!`](@ref) joins the
path to the lab output port, and `point` names that port, so no extra connector is added.
The Jones matrix `solution.J` is expressed in the lab basis, and it requires `labframe!` as
the path's last segment.
"""

# ╔═╡ 7cbe7791-4245-41fb-a265-2a0eb74bc289
begin
    path = PathModel()
    straight!(path; length = 0.03)
    bend!(path; radius = radius_m, angle = 2π * 2, axis_angle = deg2rad(90))
    straight!(path; length = 0.03)
    bend!(path; radius = radius_m, angle = 2π * 4, axis_angle = deg2rad(67.5 - 90))
    straight!(path; length = 0.03)
    bend!(path; radius = radius_m, angle = 2π * 2, axis_angle = deg2rad(45 - 67.5))
    straight!(path; length = 0.03)
    labframe!(path; point = (0.12, 0.0, 0.0))
    model = FiberModel(path; cross_section = cross_section, T_ref_K = 297.15)
    fiber = solve(model)
end

# ╔═╡ c8ac4d94-e4ac-463d-8cc5-3582a03a4e20
md"""
The fiber is 0.97 meters long, nearly all of it in the coils. Plot it to check that the
path is the one meant. The three axes of the plot are not drawn to the same scale, so the
circular loops appear as ellipses.
"""

# ╔═╡ 245bd0c4-09c8-4912-8f08-67c7373c9ec4
plot(fiber)

# ╔═╡ b6eaef98-dc2d-44a6-a133-f52bee111d99
md"""
Launch V and read off the output. The solution's `J` is a [`JonesMatrix`](@ref), which
acts on a polarization state, and [`stokes`](@ref) converts the resulting state to Stokes
parameters. The solution's
`dgd` is the differential group delay between the fiber's two polarization eigenmodes, in
seconds.
"""

# ╔═╡ eeb5ae14-e260-4569-93e7-1ab56eb6879e
begin
    problem = PropagationProblem(fiber, wavelength_m; quantities = (:J, :dgd))
    solution = solve(problem)
    J = solution.J
    output = J * V()
    println("output Stokes S1, S2, S3: ", round.(stokes(output)[2:4]; digits = 3))
    println("differential group delay: ", round(solution.dgd * 1e15; digits = 2), " fs")
end

# ╔═╡ d3c4cec2-b234-4a58-8a71-351cc4be108b
md"""
The vertical photon leaves diagonal, to within a few percent. The delay between the
polarization eigenmodes is a few femtoseconds. A photon wave packet much longer than that
delay sees the paddles as a pure rotation of its polarization, which is how the controller
is meant to act.
"""

# ╔═╡ c61872ed-816f-4811-81ef-f827ca9ec519
md"""
## Steering with the middle paddle

Before solving, predict the answer with ideal wave plates. On the Poincaré sphere, a
retarder with its fast axis at ``θ`` and a retardance ``δ`` rotates the Stokes vector
``(S_1, S_2, S_3)`` through ``δ`` about the axis ``a = (cos 2θ, sin 2θ, 0)`` on the
sphere's equator. With the outer paddles at 90 and 45 degrees and the middle paddle at
``θ``:

1. The first paddle's axis is ``(-1, 0, 0)``, which is V itself, so V is unchanged.
2. The middle paddle, a half-wave plate, rotates by ``π`` about ``a``, which reflects a
   state ``S`` to ``2(a · S)a - S``. V goes to ``(-cos 4θ, -sin 4θ, 0)``, a point that
   circles the equator ``S_3 = 0`` twice while the paddle turns through 180 degrees.
3. The last paddle, a quarter-wave plate with the axis ``(0, 1, 0)``, rotates by ``π/2``
   about ``S_2`` and turns ``S_1`` into ``S_3``.

The output is ``(0, -sin 4θ, -cos 4θ)``, with the sign of the last component set by the
sense of rotation that Bifrost's convention gives a retarder. It moves around the great
circle ``S_1 = 0``, a quarter of the way for each 22.5 degrees of paddle rotation, and
passes through L, A, R, and D. It never reaches H or V. The sweep below solves a new fiber
for each middle-paddle angle from 0 to 90 degrees in steps of 2.5 degrees, which is one
trip around the circle. A `map` over the angles is the sweep, and each pass builds the
path, the fiber, and the Jones matrix as above.
"""

# ╔═╡ 85f5df2a-dc98-488d-9449-81819ea658dc
middle_paddle_deg = 0:2.5:90;

# ╔═╡ d5ca897f-55d4-4867-adee-9915353c947f
output_states = map(middle_paddle_deg) do angle_deg
    path = PathModel()
    straight!(path; length = 0.03)
    bend!(path; radius = radius_m, angle = 2π * 2, axis_angle = deg2rad(90))
    straight!(path; length = 0.03)
    bend!(path; radius = radius_m, angle = 2π * 4, axis_angle = deg2rad(angle_deg - 90))
    straight!(path; length = 0.03)
    bend!(path; radius = radius_m, angle = 2π * 2, axis_angle = deg2rad(45 - angle_deg))
    straight!(path; length = 0.03)
    labframe!(path; point = (0.12, 0.0, 0.0))
    model = FiberModel(path; cross_section = cross_section, T_ref_K = 297.15)
    fiber = solve(model)
    problem = PropagationProblem(fiber, wavelength_m; quantities = (:J,))
    solution = solve(problem)
    J = solution.J
    stokes(J * V())
end;

# ╔═╡ 0d790b7f-af8f-4571-b2c2-1e1f31e7473a
md"""
Plot the output as seen along the ``S_1`` axis, with the unit circle dashed. Each point is
one paddle angle.
"""

# ╔═╡ 7046cc7b-9f73-4252-b771-5166909aedca
begin
    circle_angle_rad = range(0, 2π; length = 181)
    plot(cos.(circle_angle_rad), sin.(circle_angle_rad); linestyle = :dash,
         color = :gray, label = "unit circle")
    plot!([state[3] for state in output_states], [state[4] for state in output_states];
          seriestype = :scatter, label = "Bifrost output", xlabel = "S2", ylabel = "S3",
          aspect_ratio = :equal)
end

# ╔═╡ 43e0f723-146d-469a-bd45-8f168bb10c60
md"""
The points lie on the circle. Read the Stokes parameters at the four paddle angles the
prediction names.
"""

# ╔═╡ 811264ab-8d3b-45bb-a7dc-7833d55ef8b7
begin
    for angle_deg in (0, 22.5, 45, 67.5)
        state = output_states[only(findall(==(angle_deg), middle_paddle_deg))]
        println("middle paddle at ", angle_deg, " degrees: S1, S2, S3 = ",
                round.(state[2:4]; digits = 3))
    end
end

# ╔═╡ 695b7672-a94a-4f8b-b581-8b1783e6c517
md"""
These are L, A, R, and D, as predicted, and the middle paddle steers V among them in
steps of 22.5 degrees. The prediction assumed ideal plates, and the coils fall 0.7 percent
short of that. The next cell measures the shortfall against the closed form
``(0, -sin 4θ, -cos 4θ)``, and against a chain of three plates whose retardances are the
coils' own, 2 loops, 4 loops, and 2 loops of the retardance per loop computed above.
"""

# ╔═╡ 049dbed6-c482-48d7-81d0-7e2c8a7d1507
begin
    θ = deg2rad.(middle_paddle_deg)
    s1 = [state[2] for state in output_states]
    s2 = [state[3] for state in output_states]
    s3 = [state[4] for state in output_states]
    println("largest |S1|: ", round(maximum(abs.(s1)); digits = 3))
    println("largest S2 + sin(4θ): ", round(maximum(abs.(s2 .+ sin.(4θ))); digits = 4))
    println("largest S3 + cos(4θ): ", round(maximum(abs.(s3 .+ cos.(4θ))); digits = 4))
    plate_states = map(middle_paddle_deg) do angle_deg
        quarter = retarder(deg2rad(90), 2 * retardance_per_loop_rad)
        half = retarder(deg2rad(angle_deg), 4 * retardance_per_loop_rad)
        last_quarter = retarder(deg2rad(45), 2 * retardance_per_loop_rad)
        stokes(last_quarter * half * quarter * V())
    end
    difference = [maximum(abs.(collect(a) .- collect(b)))
                  for (a, b) in zip(output_states, plate_states)]
    println("largest difference from the three plates: ",
            round(maximum(difference); digits = 6))
end

# ╔═╡ 57e5899d-e828-4d70-a23e-9553866c5690
md"""
The output keeps ``|S_1|`` below 0.04, which is the retardance shortfall pushing it off
the circle, and follows the closed form in ``S_2`` and ``S_3`` to better than 0.001. The
chain of three plates with the coils' retardances reproduces Bifrost's output to the last
printed digit, so the solver and the wave-plate model agree. Plot the three Stokes
parameters against the middle paddle's angle, with the closed form dashed.
"""

# ╔═╡ a6a4452b-f3ca-4304-9b84-f7002d039c27
begin
    plot(middle_paddle_deg, output_states, :s1; label = "S1")
    plot!(middle_paddle_deg, output_states, :s2; label = "S2")
    plot!(middle_paddle_deg, output_states, :s3; label = "S3")
    plot!(middle_paddle_deg, -sin.(4θ); linestyle = :dash, color = :black,
          label = "closed form")
    plot!(middle_paddle_deg, -cos.(4θ); linestyle = :dash, color = :black, label = "")
    plot!(xlabel = "middle paddle angle (degrees)", ylabel = "normalized Stokes parameter")
end

# ╔═╡ 697c90a0-fe2d-4e11-8a7e-261a2533853c
md"""
## Reading one setting

Choose a middle-paddle angle to see the Stokes parameters for that setting. In Pluto, the
slider reads the sweep above, so each angle is a value on the 2.5 degree grid. The static
page shows the starting angle.
"""

# ╔═╡ 02a4b6e1-6d8f-4c3a-9d2e-0b5f7a1c8e34
@bind selected_paddle_deg PlutoUI.Slider(0:2.5:90; default = 67.5, show_value = true)

# ╔═╡ 3f6b9c20-84d1-4e57-a0c9-5d1e2b7a6f48
begin
    index = only(findall(==(selected_paddle_deg), middle_paddle_deg))
    selected_state = output_states[index]
    bar(["S1", "S2", "S3"], collect(selected_state[2:4]); ylims = (-1, 1),
        legend = false, ylabel = "normalized Stokes parameter",
        title = "middle paddle at $(selected_paddle_deg) degrees")
end

# ╔═╡ 9a1e7d35-2c40-4b86-8f13-6e0d4c9b2a57
md"""
## How closely must the spool radius be known?

The retardance of a coil is ``δ = 2πRN|Δβ|`` and ``Δβ`` scales as ``1/R^2``, so ``δ`` scales
as ``N/R``: a spool 1 percent too large gives each coil a retardance 1 percent too small.
To see what that does to the output, describe the radius as uncertain. Add a normal
distribution of mean 17 millimeters and standard deviation 0.2 millimeters to a
[`ParticleGroup`](@ref) with [`newparticle!`](@ref), and draw 100 samples with
[`solve`](@ref solve(::ParticleGroup)). Each sample is one radius shared by all three
coils, as if one batch of spools had been wound. Seeding Julia's random-number generator
first makes the draw, and so the numbers below, repeat.
"""

# ╔═╡ 5c8d2f41-7b90-4a63-b1e5-3d7a0f9c6e82
begin
    Random.seed!(1)
    group = ParticleGroup()
    newparticle!(group, "radius_m", Normal(0.017, 0.0002))
    draw, radius_sample_m = solve(group; nsamples = 100)
    println("sampled radius: ", radius_sample_m, " m")
end

# ╔═╡ 1b7e4a93-5d26-4c80-8a3f-9e2c6d0b7f15
md"""
Give each bend the uncertain radius, and pass `uncertainty = draw` when realizing the
fiber; the same sweep then returns, at each angle, 100 outputs instead of one.
"""

# ╔═╡ 6e3a9d57-0c18-4b42-9f76-2a5d8c1e4b90
output_states_uncertain = map(middle_paddle_deg) do angle_deg
    path = PathModel()
    straight!(path; length = 0.03)
    bend!(path; radius = radius_sample_m, angle = 2π * 2, axis_angle = deg2rad(90))
    straight!(path; length = 0.03)
    bend!(path; radius = radius_sample_m, angle = 2π * 4,
          axis_angle = deg2rad(angle_deg - 90))
    straight!(path; length = 0.03)
    bend!(path; radius = radius_sample_m, angle = 2π * 2,
          axis_angle = deg2rad(45 - angle_deg))
    straight!(path; length = 0.03)
    labframe!(path; point = (0.12, 0.0, 0.0))
    model = FiberModel(path; cross_section = cross_section, T_ref_K = 297.15)
    fiber = solve(model; uncertainty = draw)
    problem = PropagationProblem(fiber, wavelength_m; quantities = (:J,))
    solution = solve(problem)
    J = solution.J
    stokes(J * V())
end;

# ╔═╡ 8d4f1c06-3a92-4e7b-b5d8-7c0e9a2f6b31
begin
    plot(middle_paddle_deg, output_states_uncertain, :s1; label = "S1")
    plot!(middle_paddle_deg, output_states_uncertain, :s2; label = "S2")
    plot!(middle_paddle_deg, output_states_uncertain, :s3; label = "S3")
    plot!(xlabel = "middle paddle angle (degrees)", ylabel = "normalized Stokes parameter")
end

# ╔═╡ 2e9b5a78-6f13-4d04-8c27-1a4b7d3e0f69
md"""
Each curve is the mean of the 100 outputs, and its band spans the 5th to the 95th
percentile. The bands of ``S_2`` and ``S_3``, which carry the output around the circle, are
too narrow to see, while the band of ``S_1``, which measures the distance off the circle,
is visible. The cell below prints the largest standard deviation of each parameter over
the angles, and the output at 67.5°.
"""

# ╔═╡ 4a7c0d92-8e51-4f36-a9b4-5d1f3e6c8b07
begin
    for (name, index) in (("S1", 2), ("S2", 3), ("S3", 4))
        spread = [pstd(state[index]) for state in output_states_uncertain]
        println(name, ": largest standard deviation ", round(maximum(spread); digits = 4),
                " at ", middle_paddle_deg[argmax(spread)], " degrees")
    end
    state_uncertain = output_states_uncertain[only(findall(==(67.5), middle_paddle_deg))]
    println("at 67.5 degrees: S1 = ", state_uncertain[2], ", S2 = ", state_uncertain[3],
            ", S3 = ", state_uncertain[4])
end

# ╔═╡ 7e13be0a-8498-4657-a4b3-1b9bd3f7eed4
md"""
A 1.2 percent spread in the spool radius, a standard deviation of 0.2 millimeters on
17 millimeters, pushes the output off the circle by a standard deviation of up to 0.055
in ``S_1``, at 45 degrees, and moves it along the circle by less than 0.003. The paddle
angles set where the output lands on the circle, and the spool radius sets how far it
strays off.
"""

# ╔═╡ 7f2d6b18-1c85-4a09-8e3b-0d9a4c7e5f26
md"""
## What the model leaves out

Each coil here is a pure bend. A physical paddle also twists the straight spans that enter
and leave it when the spool turns, and Bifrost does not infer that twist from the bend
angle. To model it, add `twist` to the spans, as the
[twist calibration](@ref worked-twist) example does. The path also carries no tension,
spin, or core ellipticity, and `SMF28()` has a circular core by default, so bending is the
only birefringence here. Stress from the spool itself is not modeled. The 17 millimeter
radius is far larger than the 62.5 micrometer cladding radius, and the wavelength and
temperature lie within the range the glass model covers. The loop counts make quarter-
and half-wave plates at 1550 nm. The bend's retardance scales with the inverse of the
wavelength, so the same paddles land away from the target states as the wavelength moves:
slightly across the C band, and far at 1300 nm, with no error.
"""

# ╔═╡ ec7db669-8de9-4ed6-b364-78f040011b7c
md"""
## What we have made

We have modeled one coil as a wave plate, joined three paddles in one fiber, steered a
vertically polarized photon with the middle paddle, and found how closely the radius of a
spool must be known. [How to build a path](@ref how-to-build-a-path) covers the segments
used here,
[How to compute polarization observables](@ref how-to-compute-polarization-observables)
covers the output state, and
[How to make inputs uncertain](@ref how-to-make-inputs-uncertain) covers the uncertain
radius.
"""

# ╔═╡ f1a3c8e5-9b27-4d60-a4e8-6c2d0b5f7a93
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
    using MonteCarloMeasurements
    using Random
    using Plots
    using PlutoUI
    gr()
    nothing
end

# ╔═╡ Cell order:
# ╟─03e8ca18-152b-4c7f-9447-7ed48c0f4a09
# ╟─d0448f60-4915-4238-ad92-08ae0341e20e
# ╠═d64f8fe7-ff20-4a57-ad58-efa7904a7eb1
# ╟─084463c5-eb29-4467-9a8b-9aeda37738e3
# ╟─f74e6707-39ef-4f96-99db-2a40c1ed1511
# ╠═7cbe7791-4245-41fb-a265-2a0eb74bc289
# ╟─c8ac4d94-e4ac-463d-8cc5-3582a03a4e20
# ╠═245bd0c4-09c8-4912-8f08-67c7373c9ec4
# ╟─b6eaef98-dc2d-44a6-a133-f52bee111d99
# ╠═eeb5ae14-e260-4569-93e7-1ab56eb6879e
# ╟─d3c4cec2-b234-4a58-8a71-351cc4be108b
# ╟─c61872ed-816f-4811-81ef-f827ca9ec519
# ╠═85f5df2a-dc98-488d-9449-81819ea658dc
# ╠═d5ca897f-55d4-4867-adee-9915353c947f
# ╟─0d790b7f-af8f-4571-b2c2-1e1f31e7473a
# ╠═7046cc7b-9f73-4252-b771-5166909aedca
# ╟─43e0f723-146d-469a-bd45-8f168bb10c60
# ╠═811264ab-8d3b-45bb-a7dc-7833d55ef8b7
# ╟─695b7672-a94a-4f8b-b581-8b1783e6c517
# ╠═049dbed6-c482-48d7-81d0-7e2c8a7d1507
# ╟─57e5899d-e828-4d70-a23e-9553866c5690
# ╠═a6a4452b-f3ca-4304-9b84-f7002d039c27
# ╟─697c90a0-fe2d-4e11-8a7e-261a2533853c
# ╠═02a4b6e1-6d8f-4c3a-9d2e-0b5f7a1c8e34
# ╠═3f6b9c20-84d1-4e57-a0c9-5d1e2b7a6f48
# ╟─9a1e7d35-2c40-4b86-8f13-6e0d4c9b2a57
# ╠═5c8d2f41-7b90-4a63-b1e5-3d7a0f9c6e82
# ╟─1b7e4a93-5d26-4c80-8a3f-9e2c6d0b7f15
# ╠═6e3a9d57-0c18-4b42-9f76-2a5d8c1e4b90
# ╠═8d4f1c06-3a92-4e7b-b5d8-7c0e9a2f6b31
# ╟─2e9b5a78-6f13-4d04-8c27-1a4b7d3e0f69
# ╠═4a7c0d92-8e51-4f36-a9b4-5d1f3e6c8b07
# ╟─7e13be0a-8498-4657-a4b3-1b9bd3f7eed4
# ╟─7f2d6b18-1c85-4a09-8e3b-0d9a4c7e5f26
# ╟─ec7db669-8de9-4ed6-b364-78f040011b7c
# ╟─f1a3c8e5-9b27-4d60-a4e8-6c2d0b5f7a93
