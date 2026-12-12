### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# ╔═╡ 98d0c516-5006-47d1-ba79-8d6af9b7410a
md"""
# [Why is fiber spun? Suppressing polarization-mode dispersion](@id worked-spun)

A telecom fiber is never perfectly round. A core that is slightly elliptical is
birefringent, so light polarized along the long axis of the core and light polarized along
the short axis travel at different speeds. After a length ``L``, the two polarization modes
arrive a time ``\tau`` apart, the differential group delay (DGD). While the axes of the
core keep one direction along the fiber, the delay accumulates in step with the length, and
a long fiber smears a short pulse. This smearing is polarization-mode dispersion (PMD).

Fiber makers therefore *spin* the fiber [bibkey:barlow1981a](@cite). Spinning rotates the
preform about its axis while the fiber is drawn from it, which freezes into the glass a core
whose elliptical axes turn steadily along the length. The rate of that rotation is the spin
rate ``\xi``, in radians per meter. Spin belongs to the glass as drawn. It differs from the
mechanical twist that a user applies to a finished fiber, which the page on
[twist calibration](@ref worked-twist) covers.

This page asks one question. A fiber has a core of axis ratio 1.01, the ratio of the major
axis to the minor axis, and is probed at a wavelength of 1550 nanometers. By what factor
does a spin of one turn per meter cut the DGD, and how does that factor change with the
spin rate? To answer it, we derive a closed form on the Poincaré sphere and check it
against Bifrost's propagation of the same fiber. Along the way, we draw the delay against
length, vary the core's ellipticity as an uncertain input, and find which delay spinning
leaves alone.
"""

# ╔═╡ f175a8e2-31b3-44f5-a116-e1147a1cde4e
md"""
## The fiber without spin

Start from the fiber as drawn without spin. [`SMF28`](@ref) is a standard single-mode
fiber, whose core is circular by default, so it has no birefringence of its own. Give its
core the axis ratio 1.01 through `ellipticity_axis_ratio`, and fix the wavelength and the
reference temperature at which the glass is evaluated.
"""

# ╔═╡ 991d70af-8de2-43ba-89a9-7da95da3bfcc
begin
    wavelength_m = 1550e-9
    T_ref_K = 297.15
    cross_section = SMF28(; ellipticity_axis_ratio = 1.01)
end;

# ╔═╡ 3361e72a-45f5-4b6a-a113-1d3b6040941b
md"""
Next, build the fiber and ask for its DGD. In these steps, a [`PathModel`](@ref)
starts at the origin heading along ``+x``, and [`straight!`](@ref) appends a segment of
12 meters; a [`FiberModel`](@ref) binds that path to the cross section and the
reference temperature, with `spin = nothing` for the unspun glass;
[`solve`](@ref solve(::FiberModel)) realizes the fiber; a
[`PropagationProblem`](@ref) asks for the quantity `:dgd` at the wavelength; and
[`solve`](@ref solve(::PropagationProblem)) propagates light through the fiber. The DGD
does not depend on the polarization basis at the ends of the fiber, so the path needs no
[`labframe!`](@ref) segment to reach a lab output port.
"""

# ╔═╡ 34f474bb-f864-49a6-bc64-e98aceeb7068
begin
    path = PathModel()
    straight!(path; length = 12.0)
    model = FiberModel(path; cross_section, T_ref_K, spin = nothing)
    fiber = solve(model)
    problem = PropagationProblem(fiber, wavelength_m; quantities = (:dgd,))
    solution = solve(problem)
    dgd_unspun_fs = 1e15 * solution.dgd
end

# ╔═╡ 3c65e27d-da30-477d-99bd-13695f8918ed
md"""
The unspun fiber delays the two modes by about 31 femtoseconds over 12 meters. To see where
that number comes from, ask the cross section for the two quantities that set it. The
linear birefringence ``\Delta\beta`` is the difference between the propagation constants
of the two modes, and ``\partial_\omega\Delta\beta`` is its derivative with respect to
angular frequency ``\omega``. Bifrost sums two mechanisms into ``\Delta\beta``, the
noncircularity of the core and the asymmetric thermal stress that freezes into the glass as
it cools. Over a length ``L``, the two modes' group delays differ by
``L\,\partial_\omega\Delta\beta``. The sum below gives 2.58 femtoseconds for each meter, and
12 meters of it reproduces the DGD that Bifrost propagated. The beat length is the length
over which the two modes drift one wave apart.
"""

# ╔═╡ 331ca417-bc58-49fa-ad39-651283ffae0f
begin
    birefringence_rad_per_m =
        birefringence_core_noncircularity(cross_section, wavelength_m, T_ref_K) +
        birefringence_thermal_stress_asymmetric(cross_section, wavelength_m, T_ref_K)
    birefringence_dw_s_per_m =
        birefringence_core_noncircularity_dω(cross_section, wavelength_m, T_ref_K) +
        birefringence_thermal_stress_asymmetric_dω(cross_section, wavelength_m, T_ref_K)
    (; birefringence_rad_per_m,
       beat_length_m = 2π / birefringence_rad_per_m,
       dgd_per_length_fs_per_m = 1e15 * birefringence_dw_s_per_m)
end

# ╔═╡ 2d02ab04-49d9-42a0-99c8-140edff89580
md"""
## Spinning the fiber

Spin enters the model through the `spin` argument of `FiberModel`, as a constant rate in
radians per meter. It may also be `nothing`, as above, or a sinusoidal rate described in
the docstring of `FiberModel`. One turn per meter is ``\xi = 2\pi`` radians per meter,
which rotates the axes of the core once every meter. Choose the rate with the slider; the
page shows the result for one turn per meter.
"""

# ╔═╡ 28519138-50cd-4663-8489-f1c20a167a48
@bind spin_turns_per_m PlutoUI.Slider(0.25:0.25:4; default = 1.0, show_value = true)

# ╔═╡ 80e715d0-cf2e-4aee-810e-cef73b5b8c7a
spin_rad_per_m = 2π * spin_turns_per_m

# ╔═╡ d205cfca-b5d4-4c24-99e0-77ae199cf0af
md"""
Build the same 12-meter fiber, now spun, and compare the two delays.
"""

# ╔═╡ 8d14ecdd-3385-4c45-b5aa-081ef1ae5c52
dgd_spun_fs = let
    path = PathModel()
    straight!(path; length = 12.0)
    model = FiberModel(path; cross_section, T_ref_K, spin = spin_rad_per_m)
    fiber = solve(model)
    problem = PropagationProblem(fiber, wavelength_m; quantities = (:dgd,))
    solution = solve(problem)
    1e15 * solution.dgd
end

# ╔═╡ 49924bfa-7736-4c44-af5e-37469fd9faa8
(; dgd_unspun_fs, dgd_spun_fs, suppression = dgd_unspun_fs / dgd_spun_fs)

# ╔═╡ ac2befcf-4246-4c54-a06f-34037a1f019a
md"""
Spinning at one turn per meter cuts the DGD by a factor of about eight. The next section
explains this factor from the physics, and the sections after it test the explanation.
"""

# ╔═╡ c591f7de-b103-4c21-84d9-d23048f2a30a
md"""
## Where the suppression comes from

On the Poincaré sphere, the state of polarization is a unit vector ``\mathbf{s}`` in
Stokes space. A section of fiber with linear birefringence ``\Delta\beta`` whose axes sit
at angle ``\theta`` rotates ``\mathbf{s}`` about the birefringence vector
``\Delta\beta\,(\cos 2\theta, \sin 2\theta, 0)``. An angle ``\theta`` of the axes in the
fiber appears as an angle ``2\theta`` on the sphere.

Spinning sets ``\theta = \xi z``, so the birefringence vector itself turns about the third
axis at the rate ``2\xi``. In a frame that turns with the core's axes, the vector is fixed
and the frame's own rotation adds a second rotation, giving

```math
\frac{d\mathbf{s}}{dz} = \boldsymbol{\Omega} \times \mathbf{s},
\qquad
\boldsymbol{\Omega} = (\Delta\beta,\, 0,\, 2\xi),
\qquad
|\boldsymbol{\Omega}| = \sqrt{\Delta\beta^2 + 4\xi^2}.
```

The sense of the spin changes the sign of the third component of ``\boldsymbol{\Omega}``,
which the results below do not use. Half of ``|\boldsymbol{\Omega}|`` is the quantity
``\gamma`` of the closed-form Jones matrix of [bibkey:laming1989a](@cite), which
the test suite compares with Bifrost's propagation of a uniformly spun fiber.

The DGD is the magnitude of the dispersion vector ``\boldsymbol{\tau}``, which obeys the
equation [bibkey:gordon2000a](@cite)

```math
\frac{d\boldsymbol{\tau}}{dz} = \boldsymbol{\Omega}_\omega + \boldsymbol{\Omega} \times
\boldsymbol{\tau},
\qquad
\boldsymbol{\Omega}_\omega = (\partial_\omega\Delta\beta,\, 0,\, 0).
```

Only the birefringence depends on the frequency, because the spin rate does not. The turn
into the frame of the core's axes does not depend on the frequency either, so it leaves
the magnitude of ``\boldsymbol{\tau}`` alone.

Split ``\boldsymbol{\Omega}_\omega`` into a part along ``\boldsymbol{\Omega}`` and a part
perpendicular to it. The cross product does not change the part along
``\boldsymbol{\Omega}``, so that part grows in proportion to ``L``. The perpendicular part
is driven by a vector that rotates about ``\boldsymbol{\Omega}`` at the rate
``|\boldsymbol{\Omega}|``, so it stays bounded. The result is

```math
\mathrm{DGD}(L) \approx L\,\partial_\omega\Delta\beta\,
\frac{\Delta\beta}{\sqrt{\Delta\beta^2 + 4\xi^2}},
\qquad
\text{ripple} \le \frac{4\xi\,\partial_\omega\Delta\beta}{\Delta\beta^2 + 4\xi^2}.
```

The ripple repeats with the period ``2\pi/|\boldsymbol{\Omega}|`` along the fiber. At
``\xi = 0`` the first expression is the unspun delay ``L\,\partial_\omega\Delta\beta``, so
spinning divides the delay per meter by

```math
\sqrt{1 + \left(\frac{2\xi}{\Delta\beta}\right)^2}.
```

For a spin period ``L_\xi = 2\pi/\xi`` much shorter than the beat length
``L_b = 2\pi/\Delta\beta``, this factor is close to ``2L_b/L_\xi``. The cell below
evaluates the prediction for the spin rate chosen above.
"""

# ╔═╡ 5fe225a8-c70e-491c-bd32-c32281224539
begin
    spin_vector_rad_per_m = sqrt(birefringence_rad_per_m^2 + 4 * spin_rad_per_m^2)
    dgd_slope_fs_per_m = 1e15 * birefringence_dw_s_per_m *
                         birefringence_rad_per_m / spin_vector_rad_per_m
    dgd_ripple_fs = 1e15 * birefringence_dw_s_per_m *
                    4 * spin_rad_per_m / spin_vector_rad_per_m^2
    (; predicted_suppression = spin_vector_rad_per_m / birefringence_rad_per_m,
       dgd_slope_fs_per_m, dgd_ripple_fs)
end

# ╔═╡ 933e8bf4-6fba-4aaf-9f26-c541a5418dc2
md"""
The predicted factor is 8.07. The factor that Bifrost propagated is 8.06. At 12 meters,
the propagated delay lies 0.007 femtoseconds from the line of the closed form, well inside
the ripple bound of 0.40 femtoseconds. The sections that follow compare the full curves.
"""

# ╔═╡ bd8d78aa-998f-40c8-b80a-219d2f7230e8
md"""
## The delay along the fiber

The closed form predicts more than the factor at one length. Sweep the length from 5
centimeters to 6 meters, and propagate the unspun and the spun fiber to each length. The
spacing of 5 centimeters resolves the ripple, whose period is about half a meter at one
turn per meter.
"""

# ╔═╡ 59dfe233-62f5-496e-a69f-a1bfac44bc76
begin
    lengths_m = 0.05:0.05:6.0
    dgd_unspun_fs_by_length = map(lengths_m) do length_m
        path = PathModel()
        straight!(path; length = length_m)
        model = FiberModel(path; cross_section, T_ref_K, spin = nothing)
        fiber = solve(model)
        problem = PropagationProblem(fiber, wavelength_m; quantities = (:dgd,))
        solution = solve(problem)
        1e15 * solution.dgd
    end
end;

# ╔═╡ fa26e509-9025-40ca-ba49-931c0a211dee
dgd_spun_fs_by_length = map(lengths_m) do length_m
    path = PathModel()
    straight!(path; length = length_m)
    model = FiberModel(path; cross_section, T_ref_K, spin = spin_rad_per_m)
    fiber = solve(model)
    problem = PropagationProblem(fiber, wavelength_m; quantities = (:dgd,))
    solution = solve(problem)
    1e15 * solution.dgd
end;

# ╔═╡ a02277b0-00c3-42bf-b005-1a43b4c5f9c0
begin
    plot(lengths_m, dgd_unspun_fs_by_length; label = "unspun",
         xlabel = "fiber length (m)", ylabel = "DGD (fs)", legend = :topleft)
    plot!(lengths_m, dgd_spun_fs_by_length; label = "spun")
    plot!(lengths_m, dgd_slope_fs_per_m .* lengths_m; label = "closed-form slope",
          linestyle = :dash)
end

# ╔═╡ 2fd39897-b927-4dbe-b444-755aca910424
(; largest_departure_fs = maximum(abs.(dgd_spun_fs_by_length .-
                                      dgd_slope_fs_per_m .* lengths_m)),
   dgd_ripple_fs)

# ╔═╡ 6bcff3e2-b45f-445d-bf9c-9d63f6988410
md"""
The unspun delay is a straight line of slope 2.58 femtoseconds per meter. The spun delay
rises along a line of slope 0.32 femtoseconds per meter, the dashed line from the closed
form, and oscillates above it with the period of half a meter that the derivation gives.
The oscillation never takes the delay more than 0.33 femtoseconds above the line, within
the bound of 0.40 femtoseconds that the derivation gives for this spin rate. So spinning
does not stop the delay from growing; it cuts its slope.
"""

# ╔═╡ 44ee3000-c60d-4d1b-b4f0-ada0955e6d84
md"""
## How fast to spin

Repeat the 12-meter fiber at nine spin rates, spaced evenly in the logarithm between a
tenth of a turn and ten turns per meter, and compare each delay with the closed form.
"""

# ╔═╡ 08cafe74-fa9a-4a90-b77e-f80195f159b6
begin
    spin_turns_per_m_values = 10 .^ range(-1, 1; length = 9)
    dgd_fs_by_spin = map(spin_turns_per_m_values) do spin_turns_per_m
        path = PathModel()
        straight!(path; length = 12.0)
        model = FiberModel(path; cross_section, T_ref_K, spin = 2π * spin_turns_per_m)
        fiber = solve(model)
        problem = PropagationProblem(fiber, wavelength_m; quantities = (:dgd,))
        solution = solve(problem)
        1e15 * solution.dgd
    end
end;

# ╔═╡ 5b1d5432-3e6b-4f62-b1ea-1c340d1d1a94
begin
    spin_rad_per_m_values = 2π .* spin_turns_per_m_values
    dgd_predicted_fs_by_spin = 12.0e15 * birefringence_dw_s_per_m .*
        birefringence_rad_per_m ./
        sqrt.(birefringence_rad_per_m^2 .+ 4 .* spin_rad_per_m_values .^ 2)
    scatter(spin_turns_per_m_values, dgd_fs_by_spin; label = "Bifrost, 12 m",
            xscale = :log10, yscale = :log10, xlabel = "spin rate (turns per meter)",
            ylabel = "DGD (fs)")
    plot!(spin_turns_per_m_values, dgd_predicted_fs_by_spin; label = "closed form")
    hline!([dgd_unspun_fs]; label = "unspun", linestyle = :dash)
end

# ╔═╡ ab11b634-6fa4-460d-b883-b3f6bc92c183
md"""
The points follow the closed form. Near a tenth of a turn per meter, where ``2\xi`` equals
``\Delta\beta``, the delay has fallen to about ``1/\sqrt{2}`` of the unspun value. Above
that rate, the delay falls in inverse proportion to the spin rate, because the factor
``\sqrt{1 + (2\xi/\Delta\beta)^2}`` approaches ``2\xi/\Delta\beta``. Each tenfold increase
in the spin rate then removes a factor of ten from the delay. The closed form leaves out
the ripple, which accounts for the small departures of the points from it.
"""

# ╔═╡ 43670339-afec-42fe-bdba-323ac2b8ab8b
md"""
## What spinning leaves alone

Spinning rotates the core's axes, so it can change only the delay that the core's
birefringence causes. Bends add birefringence of their own, whose axis lies in the plane of
the bend and does not turn with the core. To see the difference, use [`bend!`](@ref) to
coil 20 turns of fiber at a bend radius of 3 centimeters, and compare circular and
elliptical cores with and without one turn per meter of spin.
"""

# ╔═╡ f616bcba-2fdd-4ef1-b458-6bf0bacf7659
begin
    dgd_fs_by_core = map(((1.0, nothing), (1.0, 2π), (1.01, nothing), (1.01, 2π))) do core
        core_axis_ratio, core_spin_rad_per_m = core
        path = PathModel()
        bend!(path; radius = 0.03, angle = 2π * 20)
        cross_section = SMF28(; ellipticity_axis_ratio = core_axis_ratio)
        model = FiberModel(path; cross_section, T_ref_K, spin = core_spin_rad_per_m)
        fiber = solve(model)
        problem = PropagationProblem(fiber, wavelength_m; quantities = (:dgd,))
        solution = solve(problem)
        1e15 * solution.dgd
    end
    (; circular_unspun_fs = dgd_fs_by_core[1], circular_spun_fs = dgd_fs_by_core[2],
       elliptical_unspun_fs = dgd_fs_by_core[3], elliptical_spun_fs = dgd_fs_by_core[4])
end

# ╔═╡ 5af2eac2-0c69-421c-9c5b-bdc672d96fd7
md"""
For the circular core, spin changes the delay of the coil by less than a part in a
hundred million: the delay is the bend's, and spin has nothing to rotate. The elliptical
core shows the other side of the same fact. Unspun, its delay is 2.19 femtoseconds, much
smaller than the bend's 7.55. Since the DGD is the magnitude of the sum of the
dispersion vectors that each mechanism contributes, we read this as a partial cancellation
between the core's contribution and the bend's in this coil. The cancellation depends on
the angle of the core's major axis, here the default `ellipticity_axis_angle` of 0; turned
a quarter turn, the same core adds to the bend's delay instead. Spinning reduces the core's
contribution, and in this tight coil the bend's delay is so much larger that what remains
is almost exactly the bend's, 7.50 femtoseconds. In a gentler coil, where the bend
contributes less, the core's reduced share can still dominate. So spinning suppresses the
delay that comes from the core, and the fiber that results is no better than its bends
allow. The [macrobend design chart](@ref worked-macrobend) page treats the
bend delay itself.
"""

# ╔═╡ 06d6b559-d330-48af-a1ac-08408144bc85
md"""
## Uncertain core ellipticity

A real draw does not hold the core's ellipticity at one value. Represent the axis ratio as
an uncertain input. A [`ParticleGroup`](@ref) holds the distribution of each uncertain
input, [`newparticle!`](@ref) registers one, and
[`solve`](@ref solve(::ParticleGroup)) draws 100 samples from it. The distribution here is
a normal distribution of mean 1.01 and standard deviation 0.003, truncated below at 1 so
that every sample is a valid axis ratio. The draw is seeded, so the page shows the same
samples on each build.
"""

# ╔═╡ 074415af-5180-45d9-b2d9-ce802e0dd212
begin
    Random.seed!(1)
    group = ParticleGroup()
    newparticle!(group, "axis_ratio", truncated(Normal(1.01, 0.003); lower = 1.0))
    draw, axis_ratio = solve(group; nsamples = 100)
    axis_ratio
end

# ╔═╡ 242b0cef-b4af-47d8-9107-d241ac31e2ab
md"""
Build the fiber from the sampled axis ratio, give `solve` the draw that produced it, and
propagate the unspun and the spun fiber to a set of lengths. Each delay is now 100 values
at once, one for each sampled core.
"""

# ╔═╡ c7393ce6-4ae8-49cb-87ff-05d9cc998824
begin
    lengths_uncertain_m = 0.3:0.3:12.0
    dgd_unspun_fs_samples_by_length = map(lengths_uncertain_m) do length_m
        path = PathModel()
        straight!(path; length = length_m)
        cross_section = SMF28(; ellipticity_axis_ratio = axis_ratio)
        model = FiberModel(path; cross_section, T_ref_K, spin = nothing)
        fiber = solve(model; uncertainty = draw)
        problem = PropagationProblem(fiber, wavelength_m; quantities = (:dgd,))
        solution = solve(problem)
        1e15 * solution.dgd
    end
end;

# ╔═╡ a368092c-6e5c-498b-ab87-18b00b6f5926
dgd_spun_fs_samples_by_length = map(lengths_uncertain_m) do length_m
    path = PathModel()
    straight!(path; length = length_m)
    cross_section = SMF28(; ellipticity_axis_ratio = axis_ratio)
    model = FiberModel(path; cross_section, T_ref_K, spin = spin_rad_per_m)
    fiber = solve(model; uncertainty = draw)
    problem = PropagationProblem(fiber, wavelength_m; quantities = (:dgd,))
    solution = solve(problem)
    1e15 * solution.dgd
end;

# ╔═╡ 810cdc04-1331-44a0-9380-dc5ec51fd3b6
(; unspun_fs = dgd_unspun_fs_samples_by_length[end],
   spun_fs = dgd_spun_fs_samples_by_length[end])

# ╔═╡ 80db02a4-20a4-4091-9489-3f88d3c817d1
begin
    plot(lengths_uncertain_m, dgd_unspun_fs_samples_by_length, :samples; label = "unspun",
         coordinate_label = "fiber length (m)", ylabel = "DGD (fs)", legend = :topleft)
    plot!(lengths_uncertain_m, dgd_spun_fs_samples_by_length, :samples; label = "spun")
end

# ╔═╡ 135fbd5f-b38a-4690-be83-3baf8e22cc91
md"""
At 12 meters, the unspun delay is about 31 femtoseconds with a spread of about 10, and the
spun delay is about 4.2 with a spread of about 2.4. The ribbons in the figure show the
spread along the length. The spread is smaller in absolute terms for the spun fiber, but
larger relative to its mean, about 0.6 against about 0.3. The closed form explains this.
The unspun delay is proportional to ``\partial_\omega\Delta\beta``, and the spun delay to
the product ``\partial_\omega\Delta\beta\,\Delta\beta`` divided by a nearly constant
factor, so a change of the axis ratio acts on it twice. Spinning cuts the delay and also
makes it more sensitive, in relative terms, to the core's ellipticity.
"""

# ╔═╡ 10a9df18-ef50-4e51-a23c-98a58b890aeb
md"""
## Where this model stops

The model on this page is a straight fiber with a uniform core and a uniform spin rate, at
1550 nanometers and 297.15 kelvin. [Regime of Operation](@ref regime-of-operation) gives
the conditions within which Bifrost's model holds and what it leaves out. The fiber here,
with an axis ratio of 1.01, stays inside them.

Because the spin rate is uniform, the spun delay still grows in proportion to length, with
a smaller slope. A fiber whose spin rate varies along its length is a different problem,
which the sinusoidal form of `spin` allows one to pose. The related questions of how
bends, twist, and temperature move the output polarization are the subject of the pages on
[paddle polarization control](@ref worked-paddles) and
[phase and polarization drift](@ref worked-drift).
"""

# ╔═╡ 504f33ce-01b1-4da4-9a1b-db2ee9b81d26
md"""
## What we have made

We have computed the delay of a fiber without spin, spun it, derived the suppression on
the Poincaré sphere, and checked the derivation against Bifrost's propagation of the same
fiber. We have also drawn the delay along the fiber, found how the suppression depends on
the spin rate, and seen which delay spinning leaves alone.
[How to build a path](@ref how-to-build-a-path) covers spin and twist, and
[How to make inputs uncertain](@ref how-to-make-inputs-uncertain) covers the uncertain
ellipticity.
"""

# ╔═╡ 8816d13e-0489-4d69-b335-f020c42f0b39
begin
    # Draw every figure without opening a window, whatever the shell sets.
    include(joinpath(@__DIR__, "..", "..", "..", "publications", "tools", "headless.jl"))
    import Pkg
    # The documentation environment of this copy of Bifrost's repository. Activating it
    # turns off Pluto's own package manager.
    Pkg.activate(joinpath(@__DIR__, "..", ".."))
    Pkg.instantiate()
    using Bifrost
    using Distributions
    using Plots
    using PlutoUI
    using Random
    gr()
    nothing
end

# ╔═╡ Cell order:
# ╟─98d0c516-5006-47d1-ba79-8d6af9b7410a
# ╟─f175a8e2-31b3-44f5-a116-e1147a1cde4e
# ╠═991d70af-8de2-43ba-89a9-7da95da3bfcc
# ╟─3361e72a-45f5-4b6a-a113-1d3b6040941b
# ╠═34f474bb-f864-49a6-bc64-e98aceeb7068
# ╟─3c65e27d-da30-477d-99bd-13695f8918ed
# ╠═331ca417-bc58-49fa-ad39-651283ffae0f
# ╟─2d02ab04-49d9-42a0-99c8-140edff89580
# ╠═28519138-50cd-4663-8489-f1c20a167a48
# ╠═80e715d0-cf2e-4aee-810e-cef73b5b8c7a
# ╟─d205cfca-b5d4-4c24-99e0-77ae199cf0af
# ╠═8d14ecdd-3385-4c45-b5aa-081ef1ae5c52
# ╠═49924bfa-7736-4c44-af5e-37469fd9faa8
# ╟─ac2befcf-4246-4c54-a06f-34037a1f019a
# ╟─c591f7de-b103-4c21-84d9-d23048f2a30a
# ╠═5fe225a8-c70e-491c-bd32-c32281224539
# ╟─933e8bf4-6fba-4aaf-9f26-c541a5418dc2
# ╟─bd8d78aa-998f-40c8-b80a-219d2f7230e8
# ╠═59dfe233-62f5-496e-a69f-a1bfac44bc76
# ╠═fa26e509-9025-40ca-ba49-931c0a211dee
# ╠═a02277b0-00c3-42bf-b005-1a43b4c5f9c0
# ╠═2fd39897-b927-4dbe-b444-755aca910424
# ╟─6bcff3e2-b45f-445d-bf9c-9d63f6988410
# ╟─44ee3000-c60d-4d1b-b4f0-ada0955e6d84
# ╠═08cafe74-fa9a-4a90-b77e-f80195f159b6
# ╠═5b1d5432-3e6b-4f62-b1ea-1c340d1d1a94
# ╟─ab11b634-6fa4-460d-b883-b3f6bc92c183
# ╟─43670339-afec-42fe-bdba-323ac2b8ab8b
# ╠═f616bcba-2fdd-4ef1-b458-6bf0bacf7659
# ╟─5af2eac2-0c69-421c-9c5b-bdc672d96fd7
# ╟─06d6b559-d330-48af-a1ac-08408144bc85
# ╠═074415af-5180-45d9-b2d9-ce802e0dd212
# ╟─242b0cef-b4af-47d8-9107-d241ac31e2ab
# ╠═c7393ce6-4ae8-49cb-87ff-05d9cc998824
# ╠═a368092c-6e5c-498b-ab87-18b00b6f5926
# ╠═810cdc04-1331-44a0-9380-dc5ec51fd3b6
# ╠═80db02a4-20a4-4091-9489-3f88d3c817d1
# ╟─135fbd5f-b38a-4690-be83-3baf8e22cc91
# ╟─10a9df18-ef50-4e51-a23c-98a58b890aeb
# ╟─504f33ce-01b1-4da4-9a1b-db2ee9b81d26
# ╟─8816d13e-0489-4d69-b335-f020c42f0b39
