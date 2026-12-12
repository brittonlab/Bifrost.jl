### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# ╔═╡ 92ce3656-0d8c-4e91-b8de-fd2cead212af
md"""
# [How tightly can you coil a fiber? Bend birefringence against radius](@id worked-macrobend)

Bifrost does not model bend loss, which in practice sets how small a radius a fiber
tolerates. This page answers its question for the birefringence of a coil only.

A fiber coiled into a few loops, as in a transceiver, a patch panel, or a hand-wound
polarization paddle, is bent, and the bend makes it a weak linear retarder. This page asks
how the coil's radius trades off against two quantities: the retardance the coil adds
between the two polarizations, and the differential group delay (DGD) between them, for a
coil of a fixed number of loops. Tighter coils give more birefringence, but a coil also
grows shorter as it tightens, so the coil's retardance and delay grow more slowly than its
birefringence. The answer is a design
chart, and the largest radius at which a coil of a few loops acts as a quarter-wave plate.

The page uses [`PathModel`](@ref) to describe a coil, [`FiberModel`](@ref) and
[`solve`](@ref solve(::FiberModel)) to build the fiber, and
[`PropagationProblem`](@ref) to ask for its Jones matrix and DGD. It also uses a
[`ParticleGroup`](@ref) to ask how an uncertain winding radius spreads the answer. For
other uses of a coil as a polarization element, see
[paddle polarization control](@ref worked-paddles).
"""

# ╔═╡ fa373547-cb47-46d6-b4f3-8b34ae1b1eb7
md"""
## Bend birefringence

Bending squeezes one side of the glass and stretches the other. The resulting stress
changes the refractive index through the photoelastic effect, differently for light
polarized in the plane of the bend and perpendicular to it. For a fiber of cladding radius
``r_1`` bent to radius ``R``, the difference between the propagation constants of the two
linear polarizations is

```math
Δβ = k_0 n_0^3 (p_{11} - p_{12}) (1 + ν) r_1^2 / (4 R^2)
```

where ``k_0 = 2π/λ`` is the vacuum wavenumber, ``n_0`` is the core index, ``p_{11}`` and
``p_{12}`` are the photoelastic constants of the glass, and ``ν`` is its Poisson ratio.
Bifrost evaluates this expression, which follows [bibkey:ulrich1980a](@cite), as
[`birefringence_bending`](@ref Bifrost.FiberCS._birefringence_bending). The ``1/R^2``
dependence is the physics to keep in mind: halving the radius quadruples the
birefringence. Here ``Δβ`` is the propagation constant
of the polarization in the plane of the bend minus that of the polarization perpendicular
to it. For silica, ``p_{11} - p_{12}`` is negative, so ``Δβ`` is negative and the
polarization in the plane of the bend is the fast one.

The retardance of a bent length ``L`` is ``|Δβ| L``, and the length over which the two
polarizations slip by one full cycle is the beat length ``2π/|Δβ|``. The cell below
computes ``Δβ`` for [`SMF28`](@ref) at a wavelength of 1550 nanometers from the glass
constants alone, and compares it with Bifrost's own function at a bend radius you choose.
"""

# ╔═╡ dcc56828-afe6-450b-a5bf-abf1ada255ac
@bind radius_mm PlutoUI.Slider(6:0.5:50; default = 15, show_value = true)

# ╔═╡ 5b3ada03-ca27-4741-b3ad-b34968014b8f
begin
    cross_section = SMF28()
    wavelength_m = 1550e-9
    T_ref_K = 297.15
    radius_m = radius_mm * 1e-3
    n0 = refractive_index(cross_section.core_material, wavelength_m, T_ref_K)
    p11, p12 = photoelastic_constants(cross_section.core_material, T_ref_K)
    ν = poisson_ratio(cross_section.core_material, T_ref_K)
    r1_m = cross_section.cladding_diameter_m / 2
    k0_per_m = 2π / wavelength_m
    Δβ_closed_per_m = k0_per_m * n0^3 * (p11 - p12) * (1 + ν) * r1_m^2 / (4 * radius_m^2)
    Δβ_bifrost_per_m = birefringence_bending(cross_section, wavelength_m, T_ref_K;
                                             bend_curvature_per_m = 1 / radius_m)
    (Δβ_closed_per_m, Δβ_bifrost_per_m)
end

# ╔═╡ 3ca18577-707d-42e6-8532-f7ba00cf89ef
md"""
At a bend radius of $(radius_mm) mm, the closed form gives a birefringence of
$(round(Δβ_closed_per_m; digits = 3)) rad/m and Bifrost gives
$(round(Δβ_bifrost_per_m; digits = 3)) rad/m, a beat length of
$(round(2π / abs(Δβ_closed_per_m); digits = 3)) m.
"""

# ╔═╡ 5217c643-dfbc-464d-aa32-bbe7da6c9794
md"""
## A coil in a solve

Now build the coil itself. A [`PathModel`](@ref) starts at the origin heading along the
``x`` axis, and [`bend!`](@ref) appends a circular arc of the given radius and swept angle.
A coil of ``N`` loops sweeps ``2πN`` radians, so it ends where it began, heading the same
way. [`labframe!`](@ref) closes the path at the output port, which the Jones matrix in the
lab basis requires, and here the port is the origin, so it adds no fiber.

A [`FiberModel`](@ref) binds the path to a cross section and a reference temperature, and
[`solve`](@ref solve(::FiberModel)) realizes it as a fiber. Realization refuses a bend
radius below 5 millimeters, so the chart that follows starts at 6 millimeters.
Then [`solve`](@ref solve(::PropagationProblem)) of a [`PropagationProblem`](@ref) returns
the requested quantities: `J`, the Jones matrix, and `dgd`, in seconds.
"""

# ╔═╡ ab9678de-cef4-493a-abcc-446e281d3e98
@bind turns PlutoUI.Slider(1:6; default = 3, show_value = true)

# ╔═╡ 014c3d8d-227c-4596-baf1-9517e7bbf06b
begin
    path = PathModel()
    bend!(path; radius = radius_m, angle = 2π * turns)
    labframe!(path; point = (0.0, 0.0, 0.0))
    model = FiberModel(path; cross_section = cross_section, T_ref_K = T_ref_K)
    fiber = solve(model)
    problem = PropagationProblem(fiber, wavelength_m; quantities = (:J, :dgd))
    solution = solve(problem)
    solution.dgd
end

# ╔═╡ eeed525d-867f-482f-b139-53d05cf15156
md"""
The Jones matrix of a pure retarder has two eigenvalues whose phases differ by the
retardance. [`eigenpolarizations`](@ref) returns the fast and slow states of `solution.J`
with their eigenvalues, so the retardance of the coil is the phase of the slow eigenvalue
over the fast one. The phase is only defined modulo ``2π``, and a retarder with retardance
``δ`` is the same element as one with ``2π - δ`` and its axes exchanged, so
`eigenpolarizations` reports the smaller of the two. The closed-form retardance is
``|Δβ|`` times the length of the coil, ``2πRN``, wrapped the same way. The closed-form DGD
is the derivative of ``Δβ`` with respect to angular frequency, `birefringence_bending_dω`,
times that length.
"""

# ╔═╡ e0e6a51d-59c4-49ae-a663-1861f80e7e71
begin
    (; fast, slow) = eigenpolarizations(solution.J)
    retardance_solve_rad = angle(slow.eigenvalue / fast.eigenvalue)
    retardance_closed_rad = abs(Δβ_bifrost_per_m) * 2π * radius_m * turns
    retardance_closed_wrapped_rad = min(mod(retardance_closed_rad, 2π),
                                        2π - mod(retardance_closed_rad, 2π))
    Δβ_dw_s_per_m = birefringence_bending_dω(cross_section, wavelength_m, T_ref_K;
                                             bend_curvature_per_m = 1 / radius_m)
    dgd_closed_s = abs(Δβ_dw_s_per_m) * 2π * radius_m * turns
    (retardance_solve_rad, retardance_closed_wrapped_rad)
end

# ╔═╡ 3b96061f-261d-4e6d-a0e3-8c51668300a1
md"""
A $(turns)-loop coil of radius $(radius_mm) mm is
$(round(2π * radius_m * turns; digits = 3)) m of fiber. Its retardance is
$(round(retardance_closed_rad; digits = 3)) rad before
wrapping, which is $(round(retardance_closed_wrapped_rad; digits = 4)) rad after, and the
solve gives $(round(retardance_solve_rad; digits = 4)) rad. Its DGD is
$(round(solution.dgd * 1e15; digits = 4)) fs from the solve and
$(round(dgd_closed_s * 1e15; digits = 4)) fs from the closed form.
"""

# ╔═╡ ea8db81d-e3d0-419b-9d98-2fc81aa4fd30
md"""
## The design chart

Sweep the radius from 6 to 50 millimeters at the number of loops chosen above. Each point
of the DGD is a separate solve of a coil. The beat length and the retardance come from the
bend's birefringence directly; a retardance read from a solved Jones matrix would be folded
back into the range from 0 to ``π``. The chart shows three things.

- The beat length ``2π/|Δβ|``, which belongs to the bend alone and does not depend on how
  many loops are wound.
- The retardance of the coil, which is ``|Δβ| · 2πRN`` and so falls only as ``1/R`` where
  ``Δβ`` falls as ``1/R^2``, because a larger coil is also a longer one.
- The DGD of the coil, which has the same ``1/R`` dependence.

The horizontal line on the middle panel marks a retardance of ``π/2``, a quarter-wave
plate.
"""

# ╔═╡ a3249135-3bd0-4f15-a5fb-d7c7ef0b9a73
begin
    radii_m = 10 .^ range(log10(0.006), log10(0.05); length = 10)
    sweep = map(radii_m) do bend_radius_m
        path = PathModel()
        bend!(path; radius = bend_radius_m, angle = 2π * turns)
        labframe!(path; point = (0.0, 0.0, 0.0))
        model = FiberModel(path; cross_section = cross_section, T_ref_K = T_ref_K)
        fiber = solve(model)
        problem = PropagationProblem(fiber, wavelength_m; quantities = (:J, :dgd))
        solution = solve(problem)
        (; fast, slow) = eigenpolarizations(solution.J)
        (retardance_rad = angle(slow.eigenvalue / fast.eigenvalue), dgd_s = solution.dgd)
    end
    beat_length_m = map(radii_m) do bend_radius_m
        Δβ_per_m = birefringence_bending(cross_section, wavelength_m, T_ref_K;
                                         bend_curvature_per_m = 1 / bend_radius_m)
        2π / abs(Δβ_per_m)
    end
    retardance_unwrapped_rad = map(radii_m) do bend_radius_m
        Δβ_per_m = birefringence_bending(cross_section, wavelength_m, T_ref_K;
                                         bend_curvature_per_m = 1 / bend_radius_m)
        abs(Δβ_per_m) * 2π * bend_radius_m * turns
    end
    plot_beat = plot(1e3 .* radii_m, beat_length_m; xscale = :log10, yscale = :log10,
                     marker = :circle, legend = false, xlabel = "bend radius (mm)",
                     ylabel = "beat length (m)", title = "Beat length")
    plot_retardance = plot(1e3 .* radii_m, retardance_unwrapped_rad; xscale = :log10,
                           yscale = :log10, marker = :circle, legend = false,
                           xlabel = "bend radius (mm)", ylabel = "retardance (rad)",
                           title = "$(turns)-loop coil: retardance")
    hline!(plot_retardance, [π / 2]; linestyle = :dash)
    plot_dgd = plot(1e3 .* radii_m, 1e15 .* getfield.(sweep, :dgd_s); xscale = :log10,
                    yscale = :log10, marker = :circle, legend = false,
                    xlabel = "bend radius (mm)", ylabel = "DGD (fs)",
                    title = "$(turns)-loop coil: DGD")
    plot(plot_beat, plot_retardance, plot_dgd; layout = (1, 3), size = (1000, 320),
         left_margin = 4Plots.mm, bottom_margin = 4Plots.mm)
end

# ╔═╡ 4418d96e-1c03-4da4-b989-64864937d0d5
md"""
Between 6 and 50 mm, the beat length rises from
$(round(beat_length_m[1]; digits = 3)) m to $(round(beat_length_m[end]; digits = 1)) m,
a factor of $(round(beat_length_m[end] / beat_length_m[1]; digits = 1)), while the
DGD of the coil falls from $(round(1e15 * sweep[1].dgd_s; digits = 2)) fs to
$(round(1e15 * sweep[end].dgd_s; digits = 2)) fs, a factor of
$(round(sweep[1].dgd_s / sweep[end].dgd_s; digits = 1)). The range of radii is a factor of
$(round(radii_m[end] / radii_m[1]; digits = 2)), so the beat length follows its square
and the DGD follows the radius itself, as the formula says.
"""

# ╔═╡ 6627e35c-bda9-4183-ab44-2c371833bbb5
md"""
## A quarter-wave coil

The coil is a quarter-wave plate where its retardance is an odd multiple of ``π/2``, which
happens at a series of radii; the largest is the one where it is ``π/2`` itself. Because the
retardance
is ``|Δβ| · 2πRN`` and ``Δβ = -C/R^2`` with a constant ``C`` that depends only on the
glass, wavelength, and cladding radius, it equals ``2πNC/R``. Setting this to ``π/2`` gives

```math
R = 4 N C
```

with ``C = |Δβ| R^2``, which Bifrost evaluates at any radius. The cell below finds ``R`` for
the number of loops chosen above, and solves a coil of that radius to confirm its
retardance.
"""

# ╔═╡ 7ae323e1-360e-4b6f-9831-a1537cb8b41e
C_m = abs(Δβ_bifrost_per_m) * radius_m^2

# ╔═╡ 6a231ecf-7729-4bcc-876d-4b430bbbc7c2
radius_quarter_wave_m = 4 * turns * C_m

# ╔═╡ 41552c73-6b0c-4508-989b-7fe4290af722
retardance_quarter_wave_rad = let
    path = PathModel()
    bend!(path; radius = radius_quarter_wave_m, angle = 2π * turns)
    labframe!(path; point = (0.0, 0.0, 0.0))
    model = FiberModel(path; cross_section = cross_section, T_ref_K = T_ref_K)
    fiber = solve(model)
    problem = PropagationProblem(fiber, wavelength_m; quantities = (:J, :dgd))
    solution = solve(problem)
    (; fast, slow) = eigenpolarizations(solution.J)
    angle(slow.eigenvalue / fast.eigenvalue)
end

# ╔═╡ 4cd7293b-6e25-4845-a86f-504ba5e53be0
md"""
At $(round(radius_quarter_wave_m * 1e3; digits = 2)) mm, a $(turns)-loop coil has a
retardance of $(round(retardance_quarter_wave_rad; digits = 4)) rad in the solve, against
$(round(π / 2; digits = 4)) rad for a quarter-wave plate.
"""

# ╔═╡ 8197f605-84f1-4dbe-8e52-a5fca3348ac8
md"""
## A hand-wound coil

A radius wound by hand is not exact. Because the DGD of a coil falls as ``1/R``, a relative
error in the radius should appear as the same relative error in the DGD. Register the
winding radius as a normal distribution, with a mean of 25 millimeters and a standard
deviation of 1 millimeter, truncated at 6 millimeters so that no sample falls below
the 5 millimeter floor. [`solve`](@ref solve(::ParticleGroup)) draws 100 samples, and
each sample is one coil. The draw is seeded, so the page shows the same samples on each
build.
"""

# ╔═╡ 8b1cda0e-4600-43bf-a751-fefca7882a66
begin
    Random.seed!(1)
    group = ParticleGroup()
    radius_distribution = truncated(Normal(25e-3, 1e-3); lower = 6e-3)
    newparticle!(group, "winding_radius_m", radius_distribution)
    draw, winding_radius_m = solve(group; nsamples = 100)
    winding_radius_m
end

# ╔═╡ 3eaf7bd9-0b60-42e4-bfe2-95c04e6fc9e5
dgd_hand_wound_s = let
    path = PathModel()
    bend!(path; radius = winding_radius_m, angle = 2π * turns)
    labframe!(path; point = (0.0, 0.0, 0.0))
    model = FiberModel(path; cross_section = cross_section, T_ref_K = T_ref_K)
    fiber = solve(model; uncertainty = draw)
    problem = PropagationProblem(fiber, wavelength_m; quantities = (:J, :dgd))
    solution = solve(problem)
    solution.dgd
end

# ╔═╡ 880dfffe-484f-41f0-a1e9-7f8ceaad7b3a
md"""
The winding radius has a relative spread of
$(round(100 * pstd(winding_radius_m) / pmean(winding_radius_m); digits = 2)) percent,
and the DGD of the coil, which is $(round(1e15 * pmean(dgd_hand_wound_s); digits = 3)) fs
on average, has a relative spread of
$(round(100 * pstd(dgd_hand_wound_s) / pmean(dgd_hand_wound_s); digits = 2)) percent.
"""

# ╔═╡ 47fa1ad8-9aeb-47f9-8d58-51db8495f556
md"""
## What the chart does and does not cover

Bifrost computes bend birefringence, and from it the retardance and DGD, which are the
three quantities above. It does not compute bend loss, which grows as a coil tightens and
sets how small a radius a fiber tolerates in practice, so the lower end of this chart is
limited by loss that the chart does not show. A radius too small for the chart's formula
is also excluded by the model's own range: the formula assumes a bend radius much larger
than the cladding radius of 62.5 micrometers, and Bifrost refuses a radius below 5
millimeters.

The chart also holds only for a fiber wound without tension. Tension on a coil adds a
birefringence that grows linearly with curvature, which Bifrost supplies as
[`birefringence_tension_axial`](@ref Bifrost.FiberCS._birefringence_tension_axial) and
which this chart leaves out. The glass constants Bifrost uses are valid from 1.3 to 1.7
micrometers and from 200 to 325 kelvin.

For a coil in a fiber that is also twisted or spun, see
[twist calibration](@ref worked-twist) and [why fiber is spun](@ref worked-spun).
"""

# ╔═╡ e3814b92-1cfe-4b78-8f53-24ce9bc647bd
md"""
## What we have made

We have computed the retardance and the delay of one coil, drawn both against the radius of
the coil, found the radius at which three loops make a quarter-wave plate, and seen how a
hand-wound radius spreads the result. [How to build a path](@ref how-to-build-a-path)
covers the bend and the port used here, and
[How to make inputs uncertain](@ref how-to-make-inputs-uncertain) covers the uncertain
radius.
"""

# ╔═╡ f39f6b1b-f526-4084-845e-c637cb73d984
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
    using Random
    using MonteCarloMeasurements: pmean, pstd
    gr()
    nothing
end

# ╔═╡ Cell order:
# ╟─92ce3656-0d8c-4e91-b8de-fd2cead212af
# ╟─fa373547-cb47-46d6-b4f3-8b34ae1b1eb7
# ╠═dcc56828-afe6-450b-a5bf-abf1ada255ac
# ╠═5b3ada03-ca27-4741-b3ad-b34968014b8f
# ╟─3ca18577-707d-42e6-8532-f7ba00cf89ef
# ╟─5217c643-dfbc-464d-aa32-bbe7da6c9794
# ╠═ab9678de-cef4-493a-abcc-446e281d3e98
# ╠═014c3d8d-227c-4596-baf1-9517e7bbf06b
# ╟─eeed525d-867f-482f-b139-53d05cf15156
# ╠═e0e6a51d-59c4-49ae-a663-1861f80e7e71
# ╟─3b96061f-261d-4e6d-a0e3-8c51668300a1
# ╟─ea8db81d-e3d0-419b-9d98-2fc81aa4fd30
# ╠═a3249135-3bd0-4f15-a5fb-d7c7ef0b9a73
# ╟─4418d96e-1c03-4da4-b989-64864937d0d5
# ╟─6627e35c-bda9-4183-ab44-2c371833bbb5
# ╠═7ae323e1-360e-4b6f-9831-a1537cb8b41e
# ╠═6a231ecf-7729-4bcc-876d-4b430bbbc7c2
# ╠═41552c73-6b0c-4508-989b-7fe4290af722
# ╟─4cd7293b-6e25-4845-a86f-504ba5e53be0
# ╟─8197f605-84f1-4dbe-8e52-a5fca3348ac8
# ╠═8b1cda0e-4600-43bf-a751-fefca7882a66
# ╠═3eaf7bd9-0b60-42e4-bfe2-95c04e6fc9e5
# ╟─880dfffe-484f-41f0-a1e9-7f8ceaad7b3a
# ╟─47fa1ad8-9aeb-47f9-8d58-51db8495f556
# ╟─e3814b92-1cfe-4b78-8f53-24ce9bc647bd
# ╟─f39f6b1b-f526-4084-845e-c637cb73d984
