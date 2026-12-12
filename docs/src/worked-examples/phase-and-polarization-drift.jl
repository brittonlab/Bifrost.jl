### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# ╔═╡ 5b5953d9-6862-4a46-9b7e-d2060854ff7b
md"""
# [How far does a temperature change turn a photon's polarization and shift its phase?](@id worked-drift)

A quantum network sends information down a fiber in two ways: in a photon's polarization,
which is the qubit, and in its arrival time and optical phase, which set the timing and
the visibility of interference. Both change when the fiber's temperature changes. The
glass lengthens, its refractive index shifts, and its birefringence shifts, and the
changes accumulate coherently along the fiber, so a tiny change per meter becomes a large
change at the output.

This page asks a quantitative question about one link: a 30 m length of single-mode
telecom fiber carries light of wavelength 1550 nm, and the temperature of the fiber rises
by 20 K. How far does the polarization turn, how far does the phase delay shift, and
which of the two does spinning the fiber remove? Both answers are stated in the units an
experimenter uses.

- The polarization is a rotation angle, in degrees, on the Poincaré sphere.
- The phase delay is a time, in picoseconds.

The page then repeats the calculation with an uncertain temperature, as a laboratory
would have it, and reads the spread of the result.
"""

# ╔═╡ cf95b322-43ea-4939-b8e9-a25b8288ef47
md"""
## Two fibers that differ only in temperature

The fiber is Corning SMF-28-class fiber, which Bifrost provides as
[`SMF28`](@ref). Its core is circular by default and has no birefringence, so give it a
slight ellipticity: a ratio of major to minor axis of 1.01, which makes the
eccentricity squared ``e^2 = 1 - 1/1.01^2 \approx 0.02``. An elliptical core is linearly
birefringent, and its fast and slow axes are fixed in the glass. The retardance, which
is the phase by which one polarization runs ahead of the other, therefore accumulates
along the whole fiber.

The temperature excursion is a property of a segment of the path. Bifrost reads
`MetaAdd(:T_K, shift_K)` on a segment as a shift of `shift_K` kelvin above the model's
reference temperature `T_ref_K`. The shifted segment lengthens, and its refractive index
and birefringence take the values at the new temperature.

The two fibers share their path, cross section, and reference temperature; only the
shift differs. Two controls set the starting values for this page: the length of the
fiber and the temperature excursion. In Pluto, drag them to see the results below follow.
The excursion stops at 26 K, because the germania-doped glass is modeled only up to
325 K.
"""

# ╔═╡ b37f56e5-56a3-428b-a127-e26304fa1c7f
@bind length_m PlutoUI.Slider(5.0:5.0:60.0; default = 30.0, show_value = true)

# ╔═╡ 469b7727-aa4f-4c3c-b9eb-59d8323b6682
@bind shift_K PlutoUI.Slider(2.0:2.0:26.0; default = 20.0, show_value = true)

# ╔═╡ 9d60799d-bd72-44b6-837e-beb1f4dc6b59
md"""
A path begins at the lab origin, heading along ``+x``. Append the fiber with
[`straight!`](@ref), and end the path with [`labframe!`](@ref), which routes the fiber
to the lab output port. Bifrost reports the Jones matrix in the lab basis, with
horizontal along ``+y`` and vertical along ``+z`` at both ports, and it can do so only
for a path that ends with `labframe!`. Use the reference temperature `T_ref_K` of 297.15 K,
which is 24 °C.

Place the output port 1 m beyond the end of the fiber, on the fiber's own line. A
connector that already sits at the port has zero length, and a fiber that lengthens
would then end past the port and fail to build. The connector of 1 m is built from the
unstrained fiber and holds an expansion joint, which a change in the fiber's length
adjusts without changing the connector's length.

First build the reference fiber, which holds the excursion at zero. Bifrost's
[`FiberModel`](@ref) binds the path to the cross section and the reference temperature;
[`solve`](@ref solve(::FiberModel)) realizes it as a fiber; and
[`solve`](@ref solve(::PropagationProblem)) of a
[`PropagationProblem`](@ref) propagates light of the given wavelength through it. The
requested quantities are the Jones matrix `:J`, the differential group delay `:dgd`
(DGD), which is the delay between the two polarizations, and the common-mode `:phase`,
which is the phase that both polarizations share.
"""

# ╔═╡ d76698d7-c9cb-470c-acb0-83fbe245f07b
begin
    wavelength_m = 1550e-9
    T_ref_K = 297.15
    cross_section = SMF28(; ellipticity_axis_ratio = 1.01)
    path = PathModel()
    straight!(path; length = length_m, meta = [MetaAdd(:T_K, 0.0)])
    labframe!(path; point = (length_m + 1.0, 0.0, 0.0))
    model = FiberModel(path; cross_section = cross_section, T_ref_K = T_ref_K)
    fiber = solve(model)
    problem = PropagationProblem(fiber, wavelength_m; quantities = (:J, :dgd, :phase))
    solution = solve(problem)
    solution.dgd
end

# ╔═╡ 55c214ea-21a5-44f8-91f7-93d67559486d
md"""
The DGD is in seconds. Now build the warmed fiber with the same path and the shift from
the control. The names carry the suffix `_warm`.
"""

# ╔═╡ 980a4c50-2e88-447c-9627-e72677ece0ed
begin
    path_warm = PathModel()
    straight!(path_warm; length = length_m, meta = [MetaAdd(:T_K, shift_K)])
    labframe!(path_warm; point = (length_m + 1.0, 0.0, 0.0))
    model_warm = FiberModel(path_warm; cross_section = cross_section, T_ref_K = T_ref_K)
    fiber_warm = solve(model_warm)
    problem_warm = PropagationProblem(fiber_warm, wavelength_m;
                                      quantities = (:J, :dgd, :phase))
    solution_warm = solve(problem_warm)
    solution_warm.dgd
end

# ╔═╡ dca0b849-88b5-4589-8eb3-70aa3d060d13
md"""
Probe both fibers with light linearly polarized at 45° to the lab's horizontal,
[`D`](@ref Bifrost.PolarizationMath.Canonical.D), which lies at 45° to the fiber's
birefringence axes and so feels them most. The core's axes lie along the lab's horizontal
and vertical here, the default `ellipticity_axis_angle` of 0; for a core turned to another
angle, probe at 45° to its axes instead, since light along an axis does not move.
Multiplying the Jones matrix by the input
state gives the output state, and [`stokes`](@ref) gives its Stokes vector, whose last
three components are the point on the Poincaré sphere.

Two numbers compare the fibers.

1. The polarization rotation is the angle ``\theta`` between the two output points
   ``\hat s_0`` and ``\hat s``, found from the chord between them, which has the length
   ``2\sin(\theta/2)`` on the unit sphere. The angle found this way cannot exceed 180°,
   so a larger rotation is reported folded back:

   ```math
   \theta = 2\arcsin\frac{\lvert \hat s - \hat s_0 \rvert}{2}.
   ```

2. The phase delay shift is the change ``\Delta\varphi`` of the common-mode phase divided
   by the optical angular frequency, ``\omega = 2\pi c/\lambda``:

   ```math
   \Delta t = \frac{\Delta\varphi}{\omega}.
   ```

   The common-mode phase is also counted in optical cycles, ``\Delta\varphi/2\pi``.

For a retarder whose axes are the lab's horizontal and vertical, the Jones matrix is,
up to a common phase, ``\mathrm{diag}(e^{-i\delta/2}, e^{i\delta/2})`` with the
retardance ``\delta``. It turns the Poincaré sphere about the axis of horizontal and
vertical polarization by ``\delta``, and ``\hat D`` lies on the equator perpendicular to
that axis. The rotation of ``\hat D`` between two fibers is therefore the change of
retardance, ``\theta = \lvert \delta - \delta_0 \rvert`` modulo ``2\pi``. The last output
below computes that change from the phase of the ratio of the diagonal entries of the
Jones matrices, as a check.
"""

# ╔═╡ a965f933-9443-4f64-9760-d9a8c6365c4f
begin
    probe = Canonical.D()
    omega_rad_per_s = 2π * u.c / wavelength_m
    J = solution.J
    J_warm = solution_warm.J
    state = stokes(J * probe)
    state_warm = stokes(J_warm * probe)
    poincare = [state[2], state[3], state[4]]
    poincare_warm = [state_warm[2], state_warm[3], state_warm[4]]
    chord = sqrt(sum(abs2, poincare_warm .- poincare))
    rotation_deg = rad2deg(2 * asin(chord / 2))
    retardance_change_deg = rad2deg(angle((J_warm[2, 2] / J_warm[1, 1]) /
                                          (J[2, 2] / J[1, 1])))
    delay_shift_ps = (solution_warm.phase - solution.phase) / omega_rad_per_s * 1e12
    phase_shift_cycles = (solution_warm.phase - solution.phase) / 2π
    println("polarization rotation:   ", round(rotation_deg; digits = 2), " °")
    println("retardance change:       ", round(retardance_change_deg; digits = 2), " °")
    println("phase delay shift:       ", round(delay_shift_ps; digits = 2), " ps")
    println("common-mode phase shift: ", round(phase_shift_cycles; digits = 0), " cycles")
    println("DGD of the reference:    ", round(solution.dgd * 1e12; digits = 3), " ps")
end

# ╔═╡ 76ee294c-83c9-48bf-a50e-b4b40de92bda
md"""
The warmed fiber turns the polarization by about 38° and delays the phase by about
19 ps, which is thousands of optical cycles. The rotation equals the change of
retardance, as derived, read from the ratio of the diagonal entries; that reading holds
only because the core's axes lie along the lab's axes here. The DGD, in contrast, is a
fraction of a picosecond: the common delay shifts by a factor of about 240 more than the
DGD of the reference.

The retardance, and so the rotation, comes from the elliptical core. Check this with
a fiber of the same length whose core is circular. Its path also ends with the 1 m
connector, whose own contribution this check isolates.
"""

# ╔═╡ 08dfaa44-cc0e-446a-895a-f2b4bcb93149
let
    axis_ratios = (1.0, 1.01)
    shifts_K = (0.0, shift_K)
    control = map(Iterators.product(axis_ratios, shifts_K)) do (axis_ratio, control_shift_K)
        path = PathModel()
        straight!(path; length = length_m, meta = [MetaAdd(:T_K, control_shift_K)])
        labframe!(path; point = (length_m + 1.0, 0.0, 0.0))
        model = FiberModel(path;
                           cross_section = SMF28(; ellipticity_axis_ratio = axis_ratio),
                           T_ref_K = T_ref_K)
        fiber = solve(model)
        problem = PropagationProblem(fiber, wavelength_m; quantities = (:J,))
        solution = solve(problem)
        J = solution.J
        state = stokes(J * probe)
        [state[2], state[3], state[4]]
    end
    for k in eachindex(axis_ratios)
        chord = sqrt(sum(abs2, control[k, 2] .- control[k, 1]))
        println("axis ratio ", axis_ratios[k], ": rotation ",
                round(rad2deg(2 * asin(chord / 2)); digits = 3), " °")
    end
end

# ╔═╡ a3753668-842b-473c-80d8-1bce52cd59bc
md"""
## Coherent build-up with length and temperature

The danger of a drifting fiber is that its effect adds in phase. The retardance of a
fiber with axes fixed in the glass is ``\delta = \Delta\beta\,L``, where
``\Delta\beta`` is the difference between the propagation constants of the two
polarizations, and a shift of temperature changes ``\Delta\beta``. For a small shift,
``\theta \approx L\,\lvert \mathrm{d}\Delta\beta/\mathrm{d}T \rvert\,\Delta T``: the
rotation grows linearly with the length and with the temperature excursion. The common
phase ``\int \beta_{\mathrm{mean}}\,\mathrm{d}s`` likewise grows with the length, and
its change with temperature adds in the same way.

Check that Bifrost shows this. One sweep solves the fiber for every length and every
temperature excursion in a grid. Its body repeats the steps above for each point, and
keeps the point on the Poincaré sphere and the common-mode phase.
"""

# ╔═╡ e7329aa0-9fca-4782-9542-fe18c265da3e
begin
    lengths_m = 5.0:5.0:30.0
    shifts_K = 0.0:5.0:20.0
    sweep = map(Iterators.product(lengths_m, shifts_K)) do (sweep_length_m, sweep_shift_K)
        path = PathModel()
        straight!(path; length = sweep_length_m, meta = [MetaAdd(:T_K, sweep_shift_K)])
        labframe!(path; point = (sweep_length_m + 1.0, 0.0, 0.0))
        model = FiberModel(path; cross_section = cross_section, T_ref_K = T_ref_K)
        fiber = solve(model)
        problem = PropagationProblem(fiber, wavelength_m; quantities = (:J, :phase))
        solution = solve(problem)
        J = solution.J
        state = stokes(J * probe)
        (; poincare = [state[2], state[3], state[4]], phase_rad = solution.phase)
    end
    nothing
end

# ╔═╡ 681800b3-306b-4335-81ff-9cc6ae3dae7a
md"""
The first column of the grid, where the shift is zero, is the reference for every
length. Each rotation and each delay shift is measured against the reference of the same
length, and printed here for the largest shift.
"""

# ╔═╡ 798ad261-0b6e-4e61-abd1-3556c048bbd7
begin
    sweep_rotation_deg = [rad2deg(2 * asin(sqrt(sum(abs2, sweep[i, j].poincare .-
                                                         sweep[i, 1].poincare)) / 2))
                          for i in axes(sweep, 1), j in axes(sweep, 2)]
    sweep_delay_ps = [(sweep[i, j].phase_rad - sweep[i, 1].phase_rad) / omega_rad_per_s *
                      1e12 for i in axes(sweep, 1), j in axes(sweep, 2)]
    println("rotation per meter at the largest shift (°/m): ",
            round.(sweep_rotation_deg[:, end] ./ lengths_m; digits = 3))
    println("delay shift per meter at the largest shift (ps/m): ",
            round.(sweep_delay_ps[:, end] ./ lengths_m; digits = 3))
    println("rotation per kelvin at the longest length (°/K): ",
            round.(sweep_rotation_deg[end, 2:end] ./ shifts_K[2:end]; digits = 3))
end

# ╔═╡ 410a4c23-b960-44d0-b8d0-46ec7b14e8d0
md"""
The rotation per meter and the delay shift per meter are constant along the fiber, and
the rotation per kelvin is nearly constant across the excursions. The figures show the same
straight lines.
"""

# ╔═╡ 527f8352-50a7-40ad-b68a-2a9bdfddb5f7
let
    rotation_panel = plot(lengths_m, sweep_rotation_deg[:, end]; marker = :circle, lw = 2,
                          legend = false, xlabel = "fiber length (m)",
                          ylabel = "polarization rotation (°)")
    delay_panel = plot(lengths_m, sweep_delay_ps[:, end]; marker = :circle, lw = 2,
                       color = :red, legend = false, xlabel = "fiber length (m)",
                       ylabel = "phase delay shift (ps)")
    plot(rotation_panel, delay_panel; layout = (1, 2), size = (820, 320),
         plot_title = "Growth with length at the largest temperature shift",
         bottom_margin = 6Plots.mm, left_margin = 6Plots.mm)
end

# ╔═╡ 50cc36a3-e683-4c63-9189-f27580465777
let
    rotation_panel = plot(shifts_K, sweep_rotation_deg[end, :]; marker = :circle, lw = 2,
                          legend = false, xlabel = "temperature excursion (K)",
                          ylabel = "polarization rotation (°)")
    delay_panel = plot(shifts_K, sweep_delay_ps[end, :]; marker = :circle, lw = 2,
                       color = :red, legend = false,
                       xlabel = "temperature excursion (K)",
                       ylabel = "phase delay shift (ps)")
    plot(rotation_panel, delay_panel; layout = (1, 2), size = (820, 320),
         plot_title = "Growth with temperature at the longest length",
         bottom_margin = 6Plots.mm, left_margin = 6Plots.mm)
end

# ╔═╡ d986cc93-6735-4847-a8ac-b86f5547dafe
md"""
## Spinning the fiber removes the rotation and not the delay

A fiber is spun when it is twisted while the glass is soft and drawn, so that the axes of
its birefringence turn along the fiber. The retardance accumulated
while the axes point in one direction is partly cancelled by the retardance accumulated
while they point in others, so a spun fiber shows much less polarization change. The page
[why fiber is spun](@ref worked-spun) derives this. The common-mode phase is the
polarization average of the propagation constant, and the turning of the axes leaves that
average unchanged. Spinning should therefore leave the delay shift as it is.

Test both statements. The spin rate is a property of the model, in radians per meter, so
that the path is unchanged. Choose the rate with the control below, whose starting value
is one turn per meter.
"""

# ╔═╡ fde48e38-bd20-4f9e-9aa1-f38c7bcca59c
@bind spin_turns_per_m PlutoUI.Slider(0.5:0.5:5.0; default = 1.0, show_value = true)

# ╔═╡ 75f8044a-ebf5-4339-b9a5-88dca6ae52a8
begin
    spin_rate_rad_per_m = 2π * spin_turns_per_m
    spun = map(shifts_K) do spun_shift_K
        path = PathModel()
        straight!(path; length = lengths_m[end], meta = [MetaAdd(:T_K, spun_shift_K)])
        labframe!(path; point = (lengths_m[end] + 1.0, 0.0, 0.0))
        model = FiberModel(path; cross_section = cross_section, T_ref_K = T_ref_K,
                           spin = spin_rate_rad_per_m)
        fiber = solve(model)
        problem = PropagationProblem(fiber, wavelength_m; quantities = (:J, :phase))
        solution = solve(problem)
        J = solution.J
        state = stokes(J * probe)
        (; poincare = [state[2], state[3], state[4]], phase_rad = solution.phase)
    end
    spun_rotation_deg = [rad2deg(2 * asin(sqrt(sum(abs2, spun[j].poincare .-
                                                        spun[1].poincare)) / 2))
                         for j in eachindex(spun)]
    spun_delay_ps = [(spun[j].phase_rad - spun[1].phase_rad) / omega_rad_per_s * 1e12
                     for j in eachindex(spun)]
    println("rotation at the largest shift, spun and unspun (°): ",
            round(spun_rotation_deg[end]; digits = 2), " and ",
            round(sweep_rotation_deg[end, end]; digits = 2))
    println("delay shift at the largest shift, spun and unspun (ps): ",
            round(spun_delay_ps[end]; digits = 2), " and ",
            round(sweep_delay_ps[end, end]; digits = 2))
end

# ╔═╡ 8aac686c-4dbf-4a77-a705-f656fa6ca26a
let
    rotation_panel = plot(shifts_K, sweep_rotation_deg[end, :]; lw = 2,
                          label = "unspun", legend = :topleft,
                          xlabel = "temperature excursion (K)",
                          ylabel = "polarization rotation (°)")
    plot!(rotation_panel, shifts_K, spun_rotation_deg; lw = 2, marker = :circle,
          color = :green, label = "spun")
    delay_panel = plot(shifts_K, sweep_delay_ps[end, :]; lw = 2, label = "unspun",
                       legend = :topleft, xlabel = "temperature excursion (K)",
                       ylabel = "phase delay shift (ps)")
    scatter!(delay_panel, shifts_K, spun_delay_ps; marker = :diamond, ms = 6,
             color = :red, label = "spun")
    plot(rotation_panel, delay_panel; layout = (1, 2), size = (820, 320),
         bottom_margin = 6Plots.mm, left_margin = 6Plots.mm)
end

# ╔═╡ 9a8fa923-bbae-478f-ba9b-ae904fe5973b
md"""
Spin reduces the rotation by a factor of about eight at one turn per meter, and the
delay shifts of the spun and unspun fibers coincide. A timing drift needs a control of
the optical path length, since a spun fiber does not remove it.
"""

# ╔═╡ 1bbe9ddb-fb64-4192-a9bc-8266baee2bb5
md"""
## An uncertain temperature

A laboratory's temperature is known only within a spread. Declare the shift as a random
variable instead of a number: [`ParticleGroup`](@ref) holds the distributions,
[`newparticle!`](@ref) registers one, and [`solve`](@ref solve(::ParticleGroup)) draws
samples from them. This page takes a Gaussian shift with a standard deviation of 5 K and a
mean of zero, and draws 100 samples; both numbers are choices for the illustration. The
draw returns a context, which identifies it, and the sampled shifts as a `Particles`
value of MonteCarloMeasurements.

Use the sampled shift in the segment's `MetaAdd`, and give the draw to `solve` of the
model as `uncertainty`. Bifrost then propagates all 100 realizations of the fiber
together, and every output carries one value per sample, with the same sample position
meaning the same fiber. The loop below repeats this over the lengths of the sweep, so that
the rotation and the delay shift are measured against the unshifted reference of the
same length.
"""

# ╔═╡ 8305c103-183a-44a5-b79f-f3e41de50e89
begin
    Random.seed!(2026)
    group = ParticleGroup()
    newparticle!(group, "shift_K", Normal(0.0, 5.0))
    draw, shift_draw_K = solve(group; nsamples = 100)
    uncertain = map(lengths_m) do sweep_length_m
        path = PathModel()
        straight!(path; length = sweep_length_m, meta = [MetaAdd(:T_K, shift_draw_K)])
        labframe!(path; point = (sweep_length_m + 1.0, 0.0, 0.0))
        model = FiberModel(path; cross_section = cross_section, T_ref_K = T_ref_K)
        fiber = solve(model; uncertainty = draw)
        problem = PropagationProblem(fiber, wavelength_m; quantities = (:J, :phase))
        solution = solve(problem)
        J = solution.J
        state = stokes(J * probe)
        (; poincare = [state[2], state[3], state[4]], phase_rad = solution.phase)
    end
    uncertain_rotation_deg = [rad2deg(2 * asin(sqrt(sum(abs2, uncertain[i].poincare .-
                                                             sweep[i, 1].poincare)) / 2))
                              for i in eachindex(uncertain)]
    uncertain_delay_ps = [(uncertain[i].phase_rad - sweep[i, 1].phase_rad) /
                          omega_rad_per_s * 1e12 for i in eachindex(uncertain)]
    println("at ", lengths_m[end], " m, the rotation is ",
            round(pmean(uncertain_rotation_deg[end]); digits = 2), " ° ± ",
            round(pstd(uncertain_rotation_deg[end]); digits = 2), " °")
    println("at ", lengths_m[end], " m, the delay shift is ",
            round(pmean(uncertain_delay_ps[end]); digits = 2), " ps ± ",
            round(pstd(uncertain_delay_ps[end]); digits = 2), " ps")
end

# ╔═╡ 251d58bf-3214-444f-a764-ab6ed00282dd
md"""
`pmean` and `pstd` of MonteCarloMeasurements give the mean and the standard deviation
of the samples. The delay shift has a mean near zero, since the shift's mean is zero,
and a spread that follows the spread of the temperature. The rotation is an angle, which
has no sign, so its mean is positive even though the shift's mean is zero.

The recipe `plot(x, values, :samples)` draws a `Particles` value against its coordinate,
with a ribbon from the 5th to the 95th percentile around the mean.
"""

# ╔═╡ 03669798-89df-406e-87a4-c3ad05e9f507
let
    rotation_panel = plot(lengths_m, uncertain_rotation_deg, :samples;
                          coordinate_label = "fiber length (m)", legend = false,
                          ylabel = "polarization rotation (°)")
    delay_panel = plot(lengths_m, uncertain_delay_ps, :samples;
                       coordinate_label = "fiber length (m)", legend = false,
                       color = :red, ylabel = "phase delay shift (ps)")
    plot(rotation_panel, delay_panel; layout = (1, 2), size = (820, 320),
         plot_title = "Uncertain temperature, standard deviation 5 K",
         bottom_margin = 6Plots.mm, left_margin = 6Plots.mm)
end

# ╔═╡ a13de8e2-5bab-4ee1-a075-fe4dcf7ced8d
md"""
## The answer

Over 30 m of this fiber, a rise of 20 K turns the polarization by about 38° on the
Poincaré sphere and delays the phase by about 19 ps. Both grow linearly with the length
and with the temperature excursion. The rotation also grows with the ellipticity of the
core, here an axis ratio of 1.01, while the delay does not depend on it; past 180°, the
rotation measured as above is reported folded back. Spinning the fiber at one turn per
meter lowers the rotation about eightfold and leaves the delay shift unchanged. With a
temperature known only
to a standard deviation of 5 K, the same fiber's output spreads over several degrees of
rotation and several picoseconds of delay, as the last figure shows.

[How to make inputs uncertain](@ref how-to-make-inputs-uncertain) covers the uncertain
temperature, and
[How to compute polarization observables](@ref how-to-compute-polarization-observables)
covers the rotation of the output state. [Why is fiber spun?](@ref worked-spun) derives
the suppression by spinning.
"""

# ╔═╡ d40b7d65-742f-4116-b1a0-ed11f30f268d
begin
    # Draw every figure without opening a window, whatever the shell sets.
    include(joinpath(@__DIR__, "..", "..", "..", "publications", "tools", "headless.jl"))
    import Pkg
    # The documentation environment of this copy of Bifrost's repository. Activating it
    # turns off Pluto's own package manager.
    Pkg.activate(joinpath(@__DIR__, "..", ".."))
    Pkg.instantiate()
    using Bifrost
    using Bifrost.PolarizationMath.Canonical
    using Plots
    using PlutoUI
    using Distributions
    using Random
    using MonteCarloMeasurements: pmean, pstd
    gr()
    nothing
end

# ╔═╡ Cell order:
# ╟─5b5953d9-6862-4a46-9b7e-d2060854ff7b
# ╟─cf95b322-43ea-4939-b8e9-a25b8288ef47
# ╠═b37f56e5-56a3-428b-a127-e26304fa1c7f
# ╠═469b7727-aa4f-4c3c-b9eb-59d8323b6682
# ╟─9d60799d-bd72-44b6-837e-beb1f4dc6b59
# ╠═d76698d7-c9cb-470c-acb0-83fbe245f07b
# ╟─55c214ea-21a5-44f8-91f7-93d67559486d
# ╠═980a4c50-2e88-447c-9627-e72677ece0ed
# ╟─dca0b849-88b5-4589-8eb3-70aa3d060d13
# ╠═a965f933-9443-4f64-9760-d9a8c6365c4f
# ╟─76ee294c-83c9-48bf-a50e-b4b40de92bda
# ╠═08dfaa44-cc0e-446a-895a-f2b4bcb93149
# ╟─a3753668-842b-473c-80d8-1bce52cd59bc
# ╠═e7329aa0-9fca-4782-9542-fe18c265da3e
# ╟─681800b3-306b-4335-81ff-9cc6ae3dae7a
# ╠═798ad261-0b6e-4e61-abd1-3556c048bbd7
# ╟─410a4c23-b960-44d0-b8d0-46ec7b14e8d0
# ╠═527f8352-50a7-40ad-b68a-2a9bdfddb5f7
# ╠═50cc36a3-e683-4c63-9189-f27580465777
# ╟─d986cc93-6735-4847-a8ac-b86f5547dafe
# ╠═fde48e38-bd20-4f9e-9aa1-f38c7bcca59c
# ╠═75f8044a-ebf5-4339-b9a5-88dca6ae52a8
# ╠═8aac686c-4dbf-4a77-a705-f656fa6ca26a
# ╟─9a8fa923-bbae-478f-ba9b-ae904fe5973b
# ╟─1bbe9ddb-fb64-4192-a9bc-8266baee2bb5
# ╠═8305c103-183a-44a5-b79f-f3e41de50e89
# ╟─251d58bf-3214-444f-a764-ab6ed00282dd
# ╠═03669798-89df-406e-87a4-c3ad05e9f507
# ╟─a13de8e2-5bab-4ee1-a075-fe4dcf7ced8d
# ╟─d40b7d65-742f-4116-b1a0-ed11f30f268d
