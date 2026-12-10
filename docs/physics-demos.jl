### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# This Pluto notebook uses @bind for interactivity. When running this notebook outside of Pluto, the following 'mock version' of @bind gives bound variables a default value (instead of an error).
macro bind(def, element)
    #! format: off
    return quote
        local iv = try Base.loaded_modules[Base.PkgId(Base.UUID("6e696c72-6542-2067-7265-42206c756150"), "AbstractPlutoDingetjes")].Bonds.initial_value catch; b -> missing; end
        local el = $(esc(element))
        global $(esc(def)) = Core.applicable(Base.get, el) ? Base.get(el) : iv(el)
        el
    end
    #! format: on
end

# ╔═╡ 20c29c76-a851-5ee6-8886-d59b7ce9a6a8
begin
    # Draw every figure without opening a window, whatever the shell sets.
    include(joinpath(@__DIR__, "..", "publications", "tools", "headless.jl"))
    import Pkg
    Pkg.activate(@__DIR__)
    Pkg.instantiate()
    using Bifrost, LinearAlgebra, Printf, Statistics, Distributions
    using Bifrost.PolarizationMath: JonesVector, stokes
    import PlutoUI, Random, PlotlyBase
    using Plots
    include(joinpath(@__DIR__, "..", "test", "human", "test_helper.jl"))
    using .DemoHelper: inline_plot, dh_poincare_sphere, dh_stokes_bars, dh_stokes_ensemble
    gr()
    default(size=(720, 425), titlefontsize=12, guidefontsize=11, tickfontsize=9,
            legendfontsize=9, margin=5Plots.mm, gridalpha=0.17, linewidth=2)
    nothing
end

# ╔═╡ 182da2ad-13a7-5c48-8708-673998019b7d
Markdown.parse(raw"""
# Bifrost.jl physics demos

Seven experiments connect fiber geometry and glass composition to measurable polarization,
delay, dispersion, and Raman noise. Open this notebook in Pluto to change the paddle
angles and recompute their output. Drag the 3D figures to rotate them.
""")

# ╔═╡ 2b61269e-f129-5b8a-9552-d21513b2d34e
PlutoUI.TableOfContents(depth=2)

# ╔═╡ 14900fdc-395d-5bd7-ae4e-71597b52b13d
Markdown.parse(raw"""
## 1 · Fiber polarization control for quantum networks

Bends and stress change the polarization of light traveling through fiber. A controller
uses three coiled paddles to steer it back. Here two, four, and two loops approximate a
quarter-, half-, and quarter-wave plate at 1550 nm. Rotating a paddle changes its bend
plane. Mechanical twist in its leads would be a separate input.
""")

# ╔═╡ 361cc27b-613a-5cb2-a871-e7ef5b8463dc
function paddle_model(a, b, c)
    path = PathModel()
    radius = 0.017
    straight!(path; length=0.03)
    for (i, (turns, angle)) in enumerate(zip((2, 4, 2), (a, b, c)))
        bend!(path; radius, angle=2π*turns, axis_angle=deg2rad(angle),
              meta=[Nickname("paddle $i")])
        straight!(path; length=(i == 3 ? 0.03 : 4 * (2radius)))
    end
    xs = StepIndexCrossSection(SilicaGermaniaGlass(0.036), SilicaGermaniaGlass(0.0),
                               8.2e-6, 125e-6)
    FiberModel(path; cross_section=xs, T_ref_K=297.15)
end

# ╔═╡ 2f9f79bd-4569-5456-b245-6b237297bf49
Markdown.parse(raw"""
### The physical path

The straight fiber between adjacent paddles spans four paddle diameters. Scrub the
arc-length slider to follow the local frame through each coil.
""")

# ╔═╡ 0f786819-868c-591f-9a2e-578a1ca85b94
let
    figure = inspect(solve(paddle_model(90, 45, 45)).path; title="Three-paddle controller")
    figure.layout[:scene][:camera] = PlotlyBase.attr(eye=(x=0.10, y=-1.05, z=0.42))
    inline_plot(figure)
end

# ╔═╡ 4fa3add3-8bfa-5236-b3d9-c3dbce5ebc43
Markdown.parse(raw"""
### Steering vertical polarization

Hold the first and last paddles at 90° and 45°. The table gives the normalized Stokes
components at two settings of the middle paddle. The sphere follows the full sweep from 0°
to 180°.
""")

# ╔═╡ 3e9e706e-76da-5c5c-8688-568bb82aedcb
function output_stokes(J, input)
    s = stokes(J * JonesVector(input))
    s[2:4] ./ s[1]
end

# ╔═╡ 354d2ffa-1a89-5514-9474-ab192c9445f9
function paddle_stokes(a, b, c)
    problem = PropagationProblem(paddle_model(a, b, c), 1550e-9; quantities=(:J,))
    J = solve(problem; require_labframe=false).J
    output_stokes(J, [0.0, 1.0])
end

# ╔═╡ 6a6090ce-6456-5568-8343-48ab2ac1124c
let
    rows = [vcat("$(b)°", [@sprintf("%.3f", x) for x in paddle_stokes(90, b, 45)])
            for b in (45, 90)]
    Markdown.MD(Markdown.Table(vcat([["Middle paddle", "S₁ (H/V)", "S₂ (D/A)", "S₃ (R/L)"]],
                                    rows), [:l, :r, :r, :r]))
end

# ╔═╡ 2b280d40-06e2-500d-b0ef-ccb66d3081e6
let
    angles = 0:2.5:180
    s = paddle_stokes.(90, angles, 45)
    curve = (; s1=first.(s), s2=getindex.(s, 2), s3=last.(s), param=angles, name="Output")
    inline_plot(dh_poincare_sphere([curve]; title="Vertical launch at 1550 nm",
                                   colorbar_title="Middle paddle (°)", height=460))
end

# ╔═╡ 1b77cd4c-f362-5b35-8086-96657d31da07
Markdown.parse(raw"""
### Three-paddle polarization control

Move any paddle in the live notebook to compute a new Jones matrix. With the first paddle
at 90° and the last at 45°, compare middle-paddle settings of 45° and 90° against the
table above.
""")

# ╔═╡ 8fe07598-e5a7-5efc-89e9-46789b7d3558
md"""Paddle 1 (°) $(@bind paddle1 PlutoUI.Slider(0:2.5:180; default=90, show_value=true))"""

# ╔═╡ cee0defb-f0c0-5009-9d2f-597207972464
md"""Paddle 2 (°) $(@bind paddle2 PlutoUI.Slider(0:2.5:180; default=67.5, show_value=true))"""

# ╔═╡ f835b3e6-ad55-5922-938c-17c51f83120d
md"""Paddle 3 (°) $(@bind paddle3 PlutoUI.Slider(0:2.5:180; default=45, show_value=true))"""

# ╔═╡ 12350f0e-57b6-50d4-9385-d0c1569c5b61
inline_plot(dh_stokes_bars(paddle_stokes(paddle1, paddle2, paddle3)...;
                            title="Output Stokes components"))

# ╔═╡ 40229c75-6c02-5a90-890d-e2de522ad3bf
Markdown.parse(raw"""
## 2 · Reading fiber doping from a spec sheet

A fiber link carries single photons, entangled pairs, and squeezed light between the nodes
of a quantum network, and its dispersion and birefringence directly set the timing jitter
and polarization drift the network has to budget for. The spec sheet a vendor hands you
rarely lists the microscopic quantities that govern those effects — this lesson shows how
a forward physical model lets you recover them anyway.

Two numbers from a real datasheet — the effective group index of Corning SMF-28 at 1310 nm
and 1550 nm — turn out to be enough to *discover* the core and cladding doping, a quantity
the datasheet never prints. We then compare the recovered fiber's zero-dispersion
wavelength with the datasheet as an independent check.
""")

# ╔═╡ 10c95a98-6125-54cf-bf16-d99ec5871d07
Markdown.parse(raw"""
### The physics

Corning's SMF-28 datasheet quotes an **effective group index** of the fundamental mode,


```math
n_{g,\text{eff}} = n_\text{eff} + \omega \, \frac{\mathrm{d} n_\text{eff}}{\mathrm{d}\omega},
```


at two wavelengths and 23 °C:

| wavelength | ``n_{g,\text{eff}}`` |
| --- | --- |
| 1310 nm | 1.4674 |
| 1550 nm | 1.4679 |

The group index fixes photon time-of-flight, ``t = n_{g,\text{eff}}\,L/c`` — the quantity
a quantum-network scheduler cares about when it aligns arrival times across a link. What
the datasheet does **not** give is the glass composition. In a step-index model the guided
index is built from the core and cladding refractive indices, which in turn come from how
much the silica is doped: germania (GeO₂) raises the index, fluorine lowers it. The doping
also sets the core/cladding thermal-expansion mismatch, and the stress frozen in at draw
lowers the group index (by about ``2\times10^{-4}`` for `SMF28()`). Bifrost's
`n_group_total` computes the measured fiber's group index from that microscopic picture,
draw stress included, so we can run the model *backwards*: find the doping that reproduces
both datasheet numbers.

Bifrost already ships an `SMF28()` preset with the doping baked in. We deliberately blind
ourselves to it and rediscover the composition from the two group indices alone; the
reveal comes at the end of the demo.
""")

# ╔═╡ 6dfcd43d-d906-5c1c-9cf6-ef9a8d62134f
Markdown.parse(raw"""
### The forward model

We express composition on a single signed axis: positive means germania doping (index up),
negative means fluorine doping (index down), zero is pure fused silica. This is a modeling
constraint, not a claim about how datasheets are conventionally written: `Bifrost`'s
material layer represents a glass region as germania-doped *or* fluorine-doped, never
both, so it cannot express true co-doping. A real fiber's core or cladding may in fact be
co-doped with both species (plus others, e.g. chlorine); the signed axis below is the
composition space `Bifrost` *can* express, not the general industry practice. Everything
else — core/cladding diameters — is standard SMF-28 geometry. The dispersion calculation
below provides an independent check on the fit.
""")

# ╔═╡ 783817d7-1444-5d1c-b134-c8cbb7b3472b
begin
    # One signed doping axis: δ ≥ 0 → GeO₂ fraction δ ; δ < 0 → fluorine fraction |δ|.
    dopant(δ) = δ ≥ 0 ? SilicaGermaniaGlass(δ) : SilicaFluorinatedGlass(-δ)

    # A step-index SMF-28 cross section with independent core and cladding doping.
    smf_core_clad(δ_core, δ_clad) = StepIndexCrossSection(
        dopant(δ_core),
        dopant(δ_clad),
        8.2e-6,    # core diameter (m)
        125e-6;    # cladding diameter (m)
        manufacturer = "Corning",
        model_number = "SMF-28",
    )

    datasheet_T_K = 273.15 + 23.0                    # datasheet reference temperature, 23 °C
    λ_1310, λ_1550 = 1310e-9, 1550e-9      # m
    ng_target_1310, ng_target_1550 = 1.4674, 1.4679

    # Forward model: group index of the fundamental mode, draw stress included.
    ng(δ_core, δ_clad, λ) = n_group_total(smf_core_clad(δ_core, δ_clad), λ, datasheet_T_K)


    nothing
end

# ╔═╡ d263790a-de32-5d26-95d5-4a6bfcae116d
(; group_index_1310=ng(0.033, 0.0, λ_1310), group_index_1550=ng(0.033, 0.0, λ_1550))

# ╔═╡ 1ddc3447-dfef-5383-959b-2ae25e286006
Markdown.parse(raw"""
### Inverting the model: the "zero-line" picture

We have two unknowns (core and cladding doping) and two measurements (the group index at
each wavelength), so the problem is well posed. A good way to *see* the solution before
computing it: for each candidate core doping, find the cladding doping that reproduces the
group index at one wavelength. That traces a curve in the composition plane — one curve
per wavelength. Where the two curves cross, a single composition reproduces **both**
datasheet numbers.

At fixed core doping the group index is monotone in cladding doping, so a bracketed
bisection finds each point on a curve robustly.
""")

# ╔═╡ 0571eacf-7263-509e-a4fc-2243097658bd
begin
    # Cladding doping that reproduces `target` group index at `λ`, for a fixed core doping.
    function clad_for_target(δ_core, λ, target)
        residual(δ_clad) = ng(δ_core, δ_clad, λ) - target
        # Germania-doped or pure-silica claddings only: the draw stress inside `n_group_total`
        # needs the cladding's thermal-expansion coefficient. This search brackets the germania branch.
        lo, hi = 0.006, 0.018
        f_lo = residual(lo)
        sign(residual(hi)) != sign(f_lo) || error(
            "no cladding GeO₂ fraction in [$lo, $hi] gives n_g = $target at core $δ_core")
        for _ in 1:60
            mid = (lo + hi) / 2
            f_mid = residual(mid)
            sign(f_mid) == sign(f_lo) ? (lo = mid; f_lo = f_mid) : (hi = mid)
        end
        (lo + hi) / 2
    end

    δ_core_grid = range(0.037, 0.038; length = 40)
    zeroline_1310 = [clad_for_target(δc, λ_1310, ng_target_1310) for δc in δ_core_grid]
    zeroline_1550 = [clad_for_target(δc, λ_1550, ng_target_1550) for δc in δ_core_grid]


    nothing
end

# ╔═╡ 0d18af0b-239a-5d1f-8fb4-4e3168074bf6
let
    plot(100 .* δ_core_grid, 100 .* [zeroline_1310 zeroline_1550];
         label=["1310 nm" "1550 nm"], linestyle=[:solid :dash], lw=2.5,
         xlabel="Core germania (mol%)", ylabel="Cladding germania (mol%)",
         title="Compositions matching the measured group indices", legend=:topleft)
end

# ╔═╡ 5740a4b6-9f58-53e7-ba32-cab7f3bb6ebe
Markdown.parse(raw"""
### Solving it precisely

The crossing is where both residuals vanish at once. A two-dimensional Newton iteration
with a finite-difference Jacobian lands on it in a handful of steps.
""")

# ╔═╡ 5b497159-cf3c-5bd3-bbd1-d26eeb5011bf
begin
    function discover_doping()
        residuals(p) = [ng(p[1], p[2], λ_1310) - ng_target_1310,
                        ng(p[1], p[2], λ_1550) - ng_target_1550]
        p = [0.035, 0.003]          # [core, cladding] doping
        h = 1e-7
        for _ in 1:40
            f = residuals(p)
            J = zeros(2, 2)
            for k in 1:2
                p_pert = copy(p); p_pert[k] += h
                J[:, k] = (residuals(p_pert) - f) / h
            end
            Δp = J \ (-f)
            p = p .+ Δp
            maximum(abs.(Δp)) < 1e-11 && break
        end
        return p
    end

    δ_core, δ_clad = discover_doping()


    (; core_mol_pct=100δ_core, cladding_mol_pct=100δ_clad,
       group_index_1310=ng(δ_core, δ_clad, λ_1310), group_index_1550=ng(δ_core, δ_clad, λ_1550))
end

# ╔═╡ 647e1175-3d84-500e-a527-a66ad5351444
Markdown.parse(raw"""
### The reveal

Now we un-blind ourselves and look at Bifrost's built-in `SMF28()` preset, whose
composition we never consulted above.
""")

# ╔═╡ af3585bb-5555-59b4-9a95-3d0689cae68c
(; preset_core=SMF28().core_material, preset_cladding=SMF28().cladding_material)

# ╔═╡ 9a137cd5-1495-5dfa-8a9d-9b21652ff3cd
Markdown.parse(raw"""
The two datasheet group indices give about 3.7 mol% germania in the core and 1.3 mol% in
the cladding. The preset has about 3.6 mol% in the core and a pure silica cladding.
""")

# ╔═╡ 31a513cb-e1e3-5f02-90c7-b2011cc47bcb
Markdown.parse(raw"""
### Bonus — the recovered fiber lands the zero-dispersion wavelength

Chromatic dispersion broadens photon wavepackets and smears the timing of heralded single
photons, so a quantum link built near SMF-28's zero-dispersion wavelength (~1310 nm)
minimizes that spread. We fit only the two group indices; the dispersion is a prediction
of the recovered composition, not something we tuned. The dispersion parameter
``D_\text{CD} = -\tfrac{\lambda}{c}\,\mathrm{d}^2 n_\text{eff}/\mathrm{d}\lambda^2`` is
evaluated across the telecom window.
""")

# ╔═╡ fc041546-757d-5710-8ef4-00f5851eed64
begin
    cross_section = smf_core_clad(δ_core, δ_clad)

    # Sellmeier validity is 1300–1700 nm; stay inside it (the finite difference needs margin).
    λ_nm = collect(1305.0:2.0:1650.0)
    D_CD = [dispersion_parameter(cross_section, λ * 1e-9, datasheet_T_K) / 1e-6 for λ in λ_nm]  # ps/(nm·km)

    # First sign change of D_CD ⇒ zero-dispersion wavelength λ₀ and local slope S₀.
    function zero_dispersion(λ_nm, D_CD)
        for i in 2:length(λ_nm)
            if sign(D_CD[i]) != sign(D_CD[i - 1])
                λ0 = λ_nm[i-1] + (λ_nm[i] - λ_nm[i-1]) * (-D_CD[i-1]) / (D_CD[i] - D_CD[i-1])
                S0 = (D_CD[i] - D_CD[i-1]) / (λ_nm[i] - λ_nm[i-1])   # ps/(nm²·km)
                return (λ0, S0)
            end
        end
        error("No dispersion zero in the wavelength sweep")
    end

    λ0, S0 = zero_dispersion(λ_nm, D_CD)

    (; zero_nm=λ0, slope_ps_per_nm2_km=S0,
       dispersion_at_1550=dispersion_parameter(cross_section, 1550e-9, datasheet_T_K) / 1e-6)
end

# ╔═╡ 49bfffbd-e4f8-51dd-a278-c6e9600c9e09
let
    p = plot(λ_nm, D_CD; lw=2, label="Recovered fiber", xlabel="Wavelength (nm)",
             ylabel="Dispersion (ps/(nm·km))", title="Chromatic dispersion", legend=:bottomright)
    hline!(p, [0]; ls=:dot, color=:gray, label=false)
    vline!(p, [λ0]; ls=:dash, label=@sprintf("Zero at %.1f nm", λ0))
end

# ╔═╡ c78690a7-18a1-5cc5-b6ab-8013fd8df61a
Markdown.parse(raw"""
### How well does the recovered fiber predict dispersion?

The two measured group indices constrain two dopant fractions in a step-index model. Other
glass compositions or index profiles could fit the same two measurements. The calculated
zero-dispersion wavelength of about 1337 nm falls 13 nm beyond the datasheet range of
1304–1324 nm. Dispersion supplies an independent check because it was excluded from the
doping fit.
""")

# ╔═╡ 3f9dc8e3-6749-5cea-8480-bef1ac30dda0
Markdown.parse(raw"""
## 3 · Temperature, polarization, and phase delay

A temperature change alters both birefringence and optical path length. Launch diagonally
polarized light into 30 m of slightly elliptical fiber and compare its normalized output
Stokes vector with the reference state. The great-circle angle measures polarization
drift. Dividing the common-mode optical phase change by the optical angular frequency
gives the phase-delay shift.

The reference temperature is 277.15 K. The warmed fiber expands freely along the lab axis.
With `require_labframe=false`, the solver accepts its moving endpoint and checks that both
end tangents still define the lab polarization basis.
""")

# ╔═╡ a928c815-814b-5a70-a6bc-9499afde17fb
begin
    thermal_T_K = 277.15
    wavelength_m = 1550e-9
    omega = 2π * u.c / wavelength_m
    elliptical_core = SMF28(ellipticity_axis_ratio=1.01)
    function thermal_model(length_m, offset_K; spin=0.0)
        path = PathModel()
        straight!(path; length=length_m, meta=[MetaAdd(:T_K, offset_K)])
        FiberModel(path; cross_section=elliptical_core, T_ref_K=thermal_T_K, spin)
    end
    function thermal_solution(length_m, offset_K; spin=0.0,
                              quantities=(:J, :phase), uncertainty=nothing)
        problem = PropagationProblem(thermal_model(length_m, offset_K; spin),
                                     wavelength_m; quantities)
        solve(problem; require_labframe=false, uncertainty)
    end
    diagonal = [1.0, 1.0] / sqrt(2)
    rotation_deg(a, b) = atand(norm(cross(a, b)), dot(a, b))
    function drift(reference, warm)
        a = output_stokes(reference.J, diagonal)
        b = output_stokes(warm.J, diagonal)
        (; rotation_deg=rotation_deg(a, b), delay_ps=(warm.phase-reference.phase)/omega*1e12)
    end
    nothing
end

# ╔═╡ a3e15f8a-ace5-583f-8f07-cde750f4c457
cold_fiber = thermal_solution(30, 0);

# ╔═╡ d470b43e-5b4b-5854-9a4a-f84b50260126
drift(cold_fiber, thermal_solution(30, 20))

# ╔═╡ 63b761bc-7db5-52f4-bd65-d9ec45eac139
Markdown.parse(raw"""
### Coherent accumulation with length

Warm each fiber by 20 K and compare it to its own reference. The panels share a length
axis. Their vertical scales give rotation in degrees and phase delay in picoseconds.
""")

# ╔═╡ b26e874f-e721-50f8-924e-7f9871e9b4f6
function drift_panels(x, values; xlabel)
    rotation = plot(x, getproperty.(values, :rotation_deg); ylabel="Rotation (°)",
                    label=false, lw=2, color=:steelblue)
    delay = plot(x, getproperty.(values, :delay_ps); ylabel="Phase delay (ps)",
                 xlabel, label=false, lw=2, color=:firebrick)
    plot(rotation, delay; layout=(2, 1), link=:x, size=(720, 540))
end

# ╔═╡ 53a946f3-6182-5d88-b120-7eb94a7e28c0
let
    lengths = range(0.5, 30; length=40)
    values = [drift(thermal_solution(L, 0), thermal_solution(L, 20)) for L in lengths]
    drift_panels(lengths, values; xlabel="Fiber length (m)")
end

# ╔═╡ 8db25727-934d-5914-9246-66ed7059d36c
Markdown.parse(raw"""
### Drift at fixed length

For the 30 m fiber, sweep the temperature offset through 20 K. Each point uses the same
cold reference.
""")

# ╔═╡ aa8ca754-4f12-55b1-a621-d7e72be68580
begin
    offsets_K = 0:1:20
    unspun_drift = [drift(cold_fiber, thermal_solution(30, t)) for t in offsets_K]
    drift_panels(offsets_K, unspun_drift; xlabel="Temperature change (K)")
end

# ╔═╡ 894f2fa4-36f7-5f17-9bad-1f8db6ef17bb
Markdown.parse(raw"""
### Spun and unspun fiber

One turn of material spin per meter rotates the ellipticity axes around the fiber. Compare
each warm output with the cold output for the same spin rate. The 20° line gives an
angular reference.
""")

# ╔═╡ bf6a8d0f-23b1-58d9-b0f2-1075f6152e2c
begin
    spun_offsets_K = 0:5:20
    cold_spun = thermal_solution(30, 0; spin=2π)
    spun_drift = [drift(cold_spun, thermal_solution(30, t; spin=2π)) for t in spun_offsets_K]
    (; unspun_deg=last(unspun_drift).rotation_deg, spun_deg=last(spun_drift).rotation_deg)
end

# ╔═╡ 3a24dfb6-9797-517c-964d-4681750ad3e5
let
    p = plot(offsets_K, getproperty.(unspun_drift, :rotation_deg); label="Unspun", lw=2,
             xlabel="Temperature change (K)", ylabel="Output SOP drift (°)", legend=:topleft)
    plot!(p, spun_offsets_K, getproperty.(spun_drift, :rotation_deg);
          label="1 turn/m", marker=:circle, lw=2)
    hline!(p, [20]; label="20° reference", color=:gray, ls=:dash)
end

# ╔═╡ 8351f599-3aec-5ddd-bdce-5f6d374f144e
Markdown.parse(raw"""
### Why the timing drift remains

Material spin averages the differential response of the two polarizations. Both
polarizations still acquire a common optical phase. The diamonds show the spun fiber and
the line shows the unspun fiber.
""")

# ╔═╡ c769464a-6788-5a6f-aab0-fee8305b0add
let
    p = plot(offsets_K, getproperty.(unspun_drift, :delay_ps); label="Unspun", lw=2,
             xlabel="Temperature change (K)", ylabel="Phase-delay shift (ps)", legend=:topleft)
    scatter!(p, spun_offsets_K, getproperty.(spun_drift, :delay_ps); marker=:diamond,
             label="1 turn/m", ms=5)
end

# ╔═╡ 95d77e84-471b-56a1-a156-b673aed531aa
Markdown.parse(raw"""
### An ensemble of uncertain temperatures

Draw 200 temperature offsets from a normal distribution with standard deviation 8 K. A
single solve retains the correspondence between each sampled temperature, Jones matrix,
and phase.
""")

# ╔═╡ 39bd1c3d-2747-50c0-86f7-396fc28a85c6
begin
    temperature_draw, offset_sample = let
        group = ParticleGroup()
        newparticle!(group, "offset_K", Normal(0, 8))
        Random.seed!(2026)
        solve(group; nsamples=200)
    end
    thermal_quantities = (:J, :J_dw, :dgd, :phase)
    ensemble = thermal_solution(30, offset_sample; uncertainty=temperature_draw,
                                quantities=thermal_quantities)
    ensemble_states = dh_stokes_ensemble(ensemble.J; input=diagonal)
    cold_axis = output_stokes(cold_fiber.J, diagonal)
    ensemble_rotations = [rotation_deg(cold_axis, [a,b,c]) for (a,b,c) in
                          zip(ensemble_states.s1, ensemble_states.s2, ensemble_states.s3)]
    ensemble_delays = (ensemble.phase.particles .- cold_fiber.phase) .* (1e12 / omega)
    (; mean_rotation_deg=mean(ensemble_rotations), max_rotation_deg=maximum(ensemble_rotations),
       mean_delay_ps=mean(ensemble_delays), max_delay_ps=maximum(ensemble_delays))
end

# ╔═╡ 63ff76f8-0c2c-54cf-a752-6310995c93c9
let
    r = histogram(ensemble_rotations; xlabel="SOP rotation (°)", color=:steelblue)
    t = histogram(ensemble_delays; xlabel="Phase-delay shift (ps)", color=:indianred)
    plot(r, t; layout=(1, 2), bins=20, ylabel="Count", legend=false, size=(750, 355))
end

# ╔═╡ 16298338-fc8b-5718-aea4-36d3b527d581
Markdown.parse(raw"""
### Timing the same 200 realizations

Both paths request the Jones matrix, its frequency derivative, DGD, and common-mode phase
for exactly the same temperatures. Warm up both calls first. The elapsed times depend on
the host and on the solver tolerances.
""")

# ╔═╡ 0401a55c-6cc3-5c0f-b088-dd623cc42cf1
let
    offsets = offset_sample.particles
    single(t) = thermal_solution(30, t; quantities=thermal_quantities)
    batch() = thermal_solution(30, offset_sample; uncertainty=temperature_draw,
                               quantities=thermal_quantities)
    single(first(offsets))
    batch()
    times = [@elapsed(foreach(single, offsets)), @elapsed(batch())]
    bar(["Sequential", "Ensemble"], times; ylabel="Elapsed time (s)", legend=false,
        title="200 temperatures on a 30 m fiber", fillcolor=[:steelblue :indianred])
end

# ╔═╡ b80d5889-dea3-52ab-b0b0-763f29e4f0e7
Markdown.parse(raw"""
## 4 · Calibrating polarization rotation from mechanical twist

Physically twisting a fiber — clamping one end and rotating the other — rotates the
polarization it carries. This is not just bookkeeping about which way "up" points in a
rotated frame: twisting the glass creates a genuine **photoelastic** effect, a shear
stress in the core that makes the fiber weakly circularly birefringent, on top of whatever
the fiber's geometry does. This lesson calibrates that effect from first principles and
checks it against `Bifrost`'s propagated Jones matrix.

Two independent mechanisms are folded into "a twisted fiber," and it is worth being
precise about which one this lesson isolates:

1. **Geometric.** If the fiber core is not circular, twisting physically drags its
   fast/slow axes around with it, so a linearly birefringent fiber's axes rotate as
   you move along it.
2. **Photoelastic.** The mechanical shear from twisting is itself weakly circularly
   birefringent (Ulrich & Simon, *Appl. Opt.* **18**, 2241, 1979,
   doi:10.1364/AO.18.002241), independent of the core shape.

A **circular** core has no axes to drag around, so mechanism 1 vanishes identically and
only the photoelastic response survives — the cleanest limit in which to calibrate it.
`Bifrost`'s `SMF28()` preset defaults to a circular core (`ellipticity_axis_ratio = 1.0`),
so no extra setup is needed to reach that limit.
""")

# ╔═╡ eaff5c33-682d-59f7-81c4-a812083beab9
Markdown.parse(raw"""
### A twisted circular core

Use 5 m of circular-core SMF-28 at 297.15 K with a constant twist rate and a horizontal
input. Both end tangents point along the lab axis.
""")

# ╔═╡ 6404acc9-28aa-56e7-ab6e-e053cb319c26
function twisted_angle(rate)
    path = PathModel()
    straight!(path; length=5.0, twist=rate)
    model = FiberModel(path; cross_section=SMF28(), T_ref_K=297.15)
    J = solve(PropagationProblem(model, wavelength_m; quantities=(:J,));
              require_labframe=false).J
    s1, s2, s3 = output_stokes(J, [1.0, 0.0])
    (; azimuth_deg=atand(s2, s1)/2, circular_fraction=abs(s3))
end

# ╔═╡ 2d2b9055-e54b-57ad-aeb3-9174b4bf381a
Markdown.parse(raw"""
### Sweeping the twist rate

The linear azimuth is half the angle in the S₁–S₂ plane. The magnitude of S₃ measures any
residual circular polarization.
""")

# ╔═╡ 185a8e4b-1afe-584a-9cb6-2e8a5b5e0e3c
begin
    twist_rates = -6:1:6
    twist_output = twisted_angle.(twist_rates)
    maximum(getproperty.(twist_output, :circular_fraction))
end

# ╔═╡ 962ac54f-7a5e-5913-9375-d664c79e6d80
Markdown.parse(raw"""
### The closed form

The photoelastic circular birefringence is `Δβc = g·τ`, with the photoelastic coefficient

```
g = n² (p₁₁ − p₁₂) / 2
```

(the coefficient identified in Ulrich & Simon and, in this exact form, in Tentori,
Garcia-Weidner & Ayala-Díaz, *Opt. Fiber Technol.* **18**, 14, 2012,
doi:10.1016/j.yofte.2011.10.001). `n` is the core refractive index and `p₁₁`, `p₁₂` are
the core glass's photoelastic constants — both plain material properties, read here
directly from `Bifrost`'s material layer rather than from the twist routine under test, so
this is a genuinely independent check. A circular-core fiber is then a pure rotator, and
the accumulated circular retardance over length `L` rotates the linear output azimuth by

```
α = −g·τ·L / 2 .
```
""")

# ╔═╡ 6fe56cbf-4445-55f8-a47f-56ed071cd2d9
let
    core = SMF28().core_material
    n = refractive_index(core, wavelength_m, 297.15)
    p11, p12 = photoelastic_constants(core, 297.15)
    g = n^2 * (p11-p12) / 2
    # A linear polarization axis repeats every 180°. Anchor the sweep at zero twist.
    folded = getproperty.(twist_output, :azimuth_deg)
    azimuth = cumsum(vcat(0.0, rem.(diff(folded), 180, RoundNearest)))
    azimuth .-= azimuth[findfirst(iszero, twist_rates)]
    closed = rad2deg.(-g .* twist_rates .* 5 ./ 2)
    p = plot(twist_rates, closed; label="Closed form", lw=2, ls=:dash,
             xlabel="Mechanical twist rate (rad/m)", ylabel="Output azimuth (°)",
             title="Rotation of a horizontal input", legend=:topleft)
    scatter!(p, twist_rates, azimuth; label="Bifrost", ms=5)
end

# ╔═╡ 8239981e-bb05-5d5f-8f8b-3366c05073c6
Markdown.parse(raw"""
### Takeaway

For a circular core the simulated azimuth follows the photoelastic prediction. The
coefficient is determined independently from the refractive index and the two photoelastic
constants. With a noncircular core, twisting also rotates the intrinsic axes. The spin
experiment below isolates the effect of rotating those axes during the draw.
""")

# ╔═╡ f83c889a-88e4-578a-b6e5-75678956f3c5
Markdown.parse(raw"""
## 5 · How tightly can you coil a fiber?

Bending a fiber squeezes one side of the core and stretches the other, and that asymmetric
stress makes the fiber linearly birefringent along an axis set by the bend plane — the
same **macrobend birefringence** that gives Lesson 1's coiled-fiber paddles their
retardance. This lesson turns that mechanism into a design chart: how does bend radius
trade off against birefringence and net differential group delay (DGD) for a coil with a
fixed number of loops — the situation an engineer actually faces when routing fiber inside
a transceiver, a patch panel, or a paddle-based paddle assembly.

The governing formula (Ulrich, Rashleigh & Eickhoff, *Opt. Lett.* **5**, 273, 1980,
doi:10.1364/OL.5.000273) gives the bend-induced linear birefringence rate

```
Δβ_bend = k₀ n₀³ (p₁₁ − p₁₂)(1 + ν) r₁² / (4 R²) ,
```

where `k₀ = 2π/λ`, `n₀` is the core index, `p₁₁`, `p₁₂` the photoelastic constants, `ν`
the Poisson ratio, `r₁` the cladding radius, and `R` the bend radius. The `1/R²` scaling
is the physics to keep in mind: halving the bend radius quadruples the birefringence rate.
""")

# ╔═╡ 7a9e5ed5-4eeb-5e01-b872-9d893b5e34af
Markdown.parse(raw"""
### Setup

As in the paddle controller, `bend!` appends a circular-arc segment to a `PathModel`: `radius` sets the
bend radius `R` and `angle` the total angle swept (`2π · turns` for a coil of `turns`
complete loops). `Bifrost`'s modeled regime keeps `R` much larger than the cladding radius
(`≈ 62.5 µm` for standard fiber); the sweep below stays comfortably inside that (6–50 mm).
""")

# ╔═╡ 161f9e70-7dc4-5299-b5b6-e65e6e4b04fe
begin
    function coil_model(radius)
        path = PathModel()
        bend!(path; radius, angle=6π)
        FiberModel(path; cross_section=SMF28(), T_ref_K=297.15)
    end
    coil_radii = 10.0 .^ range(log10(0.006), log10(0.05); length=12)
    function bend_rate(radius)
        xs = SMF28()
        n = refractive_index(xs.core_material, wavelength_m, 297.15)
        p11, p12 = photoelastic_constants(xs.core_material, 297.15)
        ν = poisson_ratio(xs.core_material, 297.15)
        (2π/wavelength_m) * n^3 * (p11-p12) * (1+ν) * (xs.cladding_diameter_m/2)^2 /
            (4radius^2)
    end
    nothing
end

# ╔═╡ 346b071b-fbba-550e-b535-dc0f27697e8a
Markdown.parse(raw"""
### Checking the closed form against a real solve

Before trusting the design chart, check that the closed-form birefringence rate actually
agrees with what `solve` computes for a real coiled-fiber geometry: the two eigenvalues of
the output Jones matrix are the fast/slow polarization eigenmodes, and their phase
difference is the total retardance `Δβ_bend · length`, wrapped mod `2π`.
""")

# ╔═╡ d232b379-fbba-5c5b-abbe-c32574e26f04
let
    radii = coil_radii[[1, 6, 12]]
    folded(x) = abs(rem2pi(x, RoundNearest))
    grid = range(first(radii), last(radii); length=300)
    closed = folded.(bend_rate.(grid) .* (6π .* grid))
    measured = map(radii) do radius
        J = solve(PropagationProblem(coil_model(radius), wavelength_m; quantities=(:J,));
                  require_labframe=false).J
        a, b = eigvals(Matrix(J))
        folded(angle(a/b))
    end
    p = plot(1e3 .* grid, closed; label="Closed form", ls=:dash, lw=2, xscale=:log10, xticks=([6, 10, 20, 30, 50], ["6", "10", "20", "30", "50"]),
             xlabel="Bend radius (mm)", ylabel="Folded retardance (rad)",
             title="Retardance of a three-turn coil", legend=:topright)
    scatter!(p, 1e3 .* radii, measured; label="Bifrost", ms=5)
end

# ╔═╡ bccec1ab-c7e2-5e2c-97dd-6c349e212b72
Markdown.parse(raw"""
### The design chart

Sweep the three-turn coil from 6 to 50 mm in radius:

- The local bend birefringence determines the beat length, `2π / abs(Δβ_bend)`.
- The total differential group delay depends on the fiber length as well. Holding the
  number of turns fixed makes the length proportional to radius, so the DGD scales
  approximately as `1/R`.
""")

# ╔═╡ c256424b-09a1-544c-8fb7-6550faf6968e
plot(1e3 .* coil_radii, 2π ./ abs.(bend_rate.(coil_radii)); xscale=:log10, xticks=([6, 10, 20, 30, 50], ["6", "10", "20", "30", "50"]), yscale=:log10,
     marker=:circle, lw=2, xlabel="Bend radius (mm)", ylabel="Beat length (m)",
     title="Bend-induced beat length", legend=false)

# ╔═╡ 5c07ed67-8ca8-5a32-80b5-2c82c2367a17
let
    delays = [solve(PropagationProblem(coil_model(r), wavelength_m; quantities=(:dgd,))).dgd
              for r in coil_radii]
    plot(1e3 .* coil_radii, 1e15 .* delays; xscale=:log10, xticks=([6, 10, 20, 30, 50], ["6", "10", "20", "30", "50"]), yscale=:log10, marker=:circle,
         xlabel="Bend radius (mm)", ylabel="DGD (fs)", title="Delay of a three-turn coil",
         legend=false, lw=2)
end

# ╔═╡ 3d4bd861-cfd9-5c9f-9fac-41cd5bb84987
Markdown.parse(raw"""
### Takeaway

Macrobend birefringence is a real, `1/R²` effect on top of whatever intrinsic
birefringence the fiber already carries, and it is easy to verify independently: the
retardance a real coiled-fiber solve reports matches the closed form from Ulrich,
Rashleigh & Eickhoff to numerical precision. For a fixed number of loops, coiling tighter
*shortens* the fiber even as it strengthens the birefringence per meter, so the net DGD
only grows as `1/R` — a milder penalty than the birefringence rate alone would suggest,
but still a real design cost: the tightest turns on this chart carry about eight times the
DGD of the loosest. Unlike the mechanical twist of Lesson 4, this birefringence axis is
fixed by the *bend plane in space*, not by any material property that spin can rotate —
Lesson 6 returns to why that distinction matters.
""")

# ╔═╡ 5c46586e-f1bb-5675-942c-2d4c4f474cfa
Markdown.parse(raw"""
## 6 · Material spin and coherent differential group delay

In the temperature experiment, spinning reduced polarization drift while both fibers
accumulated a similar common-mode phase delay. Here the observable is differential group
delay, the time separation between the two principal polarization states. Sweep the
length at fixed temperature to see how a rotating ellipticity axis affects its growth.
""")

# ╔═╡ 94136f09-fbc5-52e7-8c03-7e9131276518
Markdown.parse(raw"""
### A sweep in length

Use the same slightly elliptical core and one turn per meter as in the temperature
comparison. At 297.15 K, sweep five lengths from 2 to 12 m. Each solve requests only the
differential group delay.
""")

# ╔═╡ f283c370-3437-5794-bbf8-40ccdefba6ba
begin
    dgd_lengths = range(2, 12; length=5)
    function straight_dgd_fs(length_m, spin)
        path = PathModel()
        straight!(path; length=length_m)
        model = FiberModel(path; cross_section=elliptical_core, T_ref_K=297.15, spin)
        1e15 * solve(PropagationProblem(model, wavelength_m; quantities=(:dgd,))).dgd
    end
    unspun_fs = straight_dgd_fs.(dgd_lengths, 0)
    spun_fs = straight_dgd_fs.(dgd_lengths, 2π)
    (; length_m=last(dgd_lengths), unspun_fs=last(unspun_fs), spun_fs=last(spun_fs),
       suppression=last(unspun_fs)/last(spun_fs))
end

# ╔═╡ bcbf748b-9206-577b-8c9c-37a17ffd85ba
let
    p = plot(dgd_lengths, unspun_fs; marker=:circle, label="Unspun", lw=2,
             xlabel="Fiber length (m)", ylabel="DGD (fs)", legend=:topleft)
    plot!(p, dgd_lengths, spun_fs; marker=:diamond, lw=2, label="1 turn/m")
end

# ╔═╡ 537ccc60-a5df-519f-8658-520438235fee
Markdown.parse(raw"""
### Interpreting the suppression

Spin rotates the intrinsic axes along the fiber, reducing coherent accumulation of
differential delay. These five deterministic lengths probe a different mechanism from
random mode coupling in long-haul fiber. Bend-induced axes follow the bend plane, so
spinning the glass does not eliminate the need to manage bend radius.
""")

# ╔═╡ d76cebf5-379c-5116-a05f-30101acec549
Markdown.parse(raw"""
## 7 · Raman noise in quantum and classical coexistence experiments

A strong classical signal generates spontaneous Raman photons in a weak quantum channel.
Compare Bifrost with the O-band measurements of Thomas, Kanter & Kumar (2023),
doi:10.1364/OE.504625, and Thomas et al. (2024), doi:10.1364/OPTICA.540362. The
calculations below treat spontaneous Raman scattering. The large channel separations in
these experiments suppress phase-matched four-wave mixing.
""")

# ╔═╡ c5f648f3-6869-5a14-a33f-2c03bfdf0200
Markdown.parse(raw"""
### Setup

Both papers' figures come down to the same two conversions from `nl_intensity`'s raw
output:

- **A noise *spectral density*** (thomas2023 Fig. 1(a) plots kilo-counts/s normalized
  per mW of launch power *and* per nm of detection bandwidth). `nl_intensity`'s
  scalar `dBc/Hz` output is already a density and, in the default (undepleted-pump)
  regime, is *exactly* independent of the launch power used to compute it — the
  ratio `S_noise/P_pump` cancels `P_pump` by construction — so normalizing "per mW"
  costs nothing beyond a unit conversion.
- **An absolute detected count *rate*** (thomas2023 Fig. 2(b) and thomas2024
  Fig. 2(a) plot kilo-cps/counts-per-second at a fixed detection bandwidth).
  `nl_intensity`'s `channel = (Δf_lo, Δf_hi)` keyword integrates the density over
  the receiver's actual filter bandwidth, matching the `da_silva_counts` pattern in
  `test/human/test_nonlinear.jl` section 2.

Both conversions go through the same three steps: `dBc/Hz` → linear noise-to-pump ratio →
photon flux at the quantum-channel photon energy → detected counts via the quantum
efficiency `η`. We use `HollenbeckCantrell` (`:hc`) throughout. Its response covers
frequency offsets up to 40 THz in either direction. Gaps in the curves mark wavelengths
where the offset or part of the receiver bandwidth falls outside that range.
""")

# ╔═╡ f55c0abe-4419-595b-b4cc-ffb89cbf3707
begin
    Tref7 = 297.15
    XS7 = SMF28()

    fiber_straight(L_m) = begin
        pb = PathModel()
        straight!(pb; length = L_m)
        solve(FiberModel(pb; cross_section = XS7, T_ref_K = Tref7))
    end

    const SILICA_KERR_MAX_NM = 1600.0
    const HC_MAX_OFFSET_HZ = 40e12

    # The published comparisons below share one empirical scale factor.
    const GAIN_OFFSET_DB = 14.2
    const GAIN_CORRECTION = 10.0^(-GAIN_OFFSET_DB / 10)

    # Converts nl_intensity's per-Hz noise-to-pump ratio into a detected count-rate
    # SPECTRAL DENSITY, normalized per mW of launch power and per nm of detection
    # bandwidth -- the quantity thomas2023 Fig. 1(a) plots directly.
    function sprs_density_kcps_per_mW_nm(fiber, λ_pump_m, λ_q_m, L_m, dir, P_pump_W;
                                          T_K = Tref7, η = 0.92)
        f_pump = u.c / λ_pump_m
        f_q    = u.c / λ_q_m
        Δf     = f_pump - f_q
        abs(Δf) > HC_MAX_OFFSET_HZ && return missing
        I      = P_pump_W / mode_area_eff(fiber.cross_section, λ_pump_m, T_K)
        dBcHz  = nl_intensity(:raman, fiber, f_pump, Δf, dir, L_m, I; T_K, model = :hc)
        ratio     = 10.0^(dBcHz / 10)                    # 1/Hz, independent of P_pump
        dΦ_df     = ratio * P_pump_W / (u.ħ * 2π * f_q)  # photons/s/Hz
        Hz_per_nm = (u.c / λ_q_m^2) * 1e-9
        counts_per_nm = η * dΦ_df * Hz_per_nm
        return counts_per_nm / (P_pump_W * 1e3) / 1e3    # kilo-cps/(mW*nm)
    end

    # Converts nl_intensity's channel-integrated dBc (over a fixed detection
    # bandwidth) into an absolute detected count RATE -- the quantity thomas2023
    # Fig. 2(b) and thomas2024 Fig. 2(a) plot directly.
    function sprs_counts_per_s(fiber, λ_pump_m, λ_q_m, L_m, dir, P_pump_W, bw_Hz;
                                T_K = Tref7, η = 0.92)
        f_pump = u.c / λ_pump_m
        f_q    = u.c / λ_q_m
        Δf     = f_pump - f_q
        abs(Δf) + bw_Hz / 2 > HC_MAX_OFFSET_HZ && return missing
        I      = P_pump_W / mode_area_eff(fiber.cross_section, λ_pump_m, T_K)
        chdBc  = nl_intensity(:raman, fiber, f_pump, Δf, dir, L_m, I; T_K, model = :hc,
                               channel = (Δf - bw_Hz / 2, Δf + bw_Hz / 2))
        ratio       = 10.0^(chdBc / 10)
        photon_rate = P_pump_W * ratio / (u.ħ * 2π * f_q)
        return η * photon_rate
    end
    nothing
end

# ╔═╡ ae1b39b0-f34c-5de1-a7b0-375662fe8563
Markdown.parse(raw"""
### 2023 · Noise spectrum in 25 km of SMF-28

Figure 1(a) reports noise in a 0.25 nm detection filter, normalized by pump power and
bandwidth. Points are digitized measurements. Lines show the Hollenbeck–Cantrell
prediction with the original comparison’s shared −14.2 dB gain offset. At 1617 nm the pump
lies outside the Kerr-index model, so that series has measurements alone.
""")

# ╔═╡ 8f0d8d2a-28a5-5e63-aeaf-a6f1647ddd69
FIG1A_MEASURED = Dict(
    1530 => [
        1263.38 1.290; 1264.32 1.290; 1265.00 1.371; 1265.68 1.452; 1266.49 1.452;
        1267.16 1.371; 1268.11 1.452; 1269.19 1.452; 1269.86 1.613; 1270.81 1.613;
        1271.49 1.774; 1272.84 2.742; 1273.65 1.935; 1274.32 2.097; 1275.41 2.177;
        1276.08 2.419; 1277.30 3.387; 1278.11 2.823; 1278.78 3.065; 1279.59 2.903;
        1280.27 3.710; 1280.95 4.194; 1281.62 4.597; 1282.30 5.000; 1282.97 5.968;
        1283.65 6.371; 1284.32 7.661; 1285.00 8.306; 1285.68 9.424; 1286.35 10.121;
        1287.03 11.694; 1287.70 12.032; 1288.38 12.419; 1289.05 13.871; 1289.73 14.758;
        1290.41 15.914; 1291.08 17.097; 1291.76 17.522; 1292.43 17.661; 1293.11 18.387;
        1293.78 18.898; 1294.46 19.919; 1295.14 20.215; 1295.81 20.806; 1296.49 21.048;
        1297.16 21.613; 1297.84 22.177; 1298.51 22.742; 1299.19 22.823; 1299.86 22.742;
        1300.54 22.742; 1301.22 23.065; 1301.89 23.226; 1302.57 23.306; 1303.24 23.065;
        1303.92 21.694; 1304.59 21.613; 1305.27 22.339; 1305.95 22.419; 1306.62 21.935;
        1307.30 21.855; 1307.97 23.145; 1308.65 23.742; 1309.32 25.847; 1310.00 27.097;
        1310.68 28.730; 1311.35 31.210; 1312.03 34.839; 1312.70 36.581; 1313.38 39.153;
        1314.05 40.968; 1314.73 44.048; 1315.41 45.000; 1316.08 46.855; 1316.76 47.661;
        1317.43 50.194; 1318.11 51.935; 1318.78 52.661; 1319.46 52.419; 1320.14 51.935;
        1320.81 50.941; 1321.49 48.452; 1322.16 47.115; 1322.84 45.914; 1323.51 43.925;
        1324.19 43.306; 1324.86 42.419; 1325.54 40.403; 1326.22 39.758; 1327.16 38.710;
        1327.84 37.903; 1328.51 37.473; 1329.19 36.505; 1329.86 36.048; 1330.68 36.048;
        1331.35 35.968; 1332.03 35.645; 1332.70 36.075; 1333.38 36.290; 1334.05 36.210;
        1334.73 36.183; 1335.41 37.258; 1336.08 37.688; 1336.76 38.495; 1337.43 39.496;
        1338.11 41.653; 1338.78 42.177; 1339.73 43.594; 1340.41 47.903; 1341.08 47.880;
        1341.76 47.984; 1342.43 49.387; 1343.11 52.392; 1343.78 53.145; 1344.46 53.145;
        1345.14 53.894; 1345.81 56.774; 1346.62 56.613; 1347.30 57.070; 1347.97 59.470;
        1348.65 62.072; 1349.32 64.496; 1350.00 66.290
    ],
    1550 => [
        1263.38 0.806; 1264.73 0.806; 1265.41 0.968; 1266.35 0.968; 1267.03 0.887;
        1267.97 0.968; 1268.92 0.968; 1269.59 1.129; 1270.41 1.935; 1271.76 1.290;
        1272.57 1.290; 1273.92 1.532; 1274.73 2.204; 1275.41 1.694; 1276.08 1.774;
        1276.76 1.774; 1277.43 2.097; 1278.11 1.774; 1279.46 2.097; 1280.14 2.258;
        1280.81 2.677; 1281.49 2.258; 1282.16 2.339; 1282.84 2.419; 1283.51 2.419;
        1284.19 2.581; 1284.86 2.661; 1285.54 2.581; 1286.22 2.823; 1286.89 2.984;
        1287.57 3.306; 1288.24 2.984; 1288.92 2.984; 1289.59 2.903; 1290.27 3.226;
        1291.35 3.306; 1292.03 3.306; 1292.70 2.903; 1293.51 3.548; 1294.19 3.387;
        1294.86 3.387; 1295.54 4.194; 1296.22 4.194; 1296.89 4.570; 1297.57 4.624;
        1298.24 5.876; 1298.92 6.774; 1299.59 8.266; 1300.27 8.790; 1300.95 9.140;
        1301.62 10.081; 1302.30 11.359; 1302.97 12.500; 1303.65 13.656; 1304.32 14.081;
        1305.00 14.355; 1305.68 15.726; 1306.35 17.070; 1307.03 17.903; 1307.70 18.629;
        1308.38 18.790; 1309.05 18.790; 1309.73 20.161; 1310.41 20.672; 1311.08 21.452;
        1311.89 21.774; 1312.57 21.935; 1313.24 22.742; 1313.92 23.152; 1314.59 22.984;
        1315.27 22.903; 1315.95 23.387; 1316.62 23.468; 1317.30 23.226; 1317.97 22.823;
        1318.65 22.548; 1319.32 22.097; 1320.00 22.258; 1320.68 22.258; 1321.62 22.581;
        1322.30 22.984; 1322.97 23.737; 1323.65 26.694; 1324.32 27.719; 1325.00 30.242;
        1325.68 33.355; 1326.35 36.113; 1327.03 38.613; 1327.70 42.032; 1328.38 43.806;
        1329.05 46.452; 1329.73 48.495; 1330.41 49.946; 1331.08 51.317; 1331.76 53.968;
        1332.43 54.677; 1333.11 56.331; 1333.78 55.968; 1334.46 54.892; 1335.14 53.952;
        1335.81 53.710; 1336.49 52.074; 1337.16 49.129; 1337.84 47.129; 1338.51 45.581;
        1339.19 42.151; 1340.00 40.484; 1340.68 38.871; 1341.35 37.903; 1342.03 35.242;
        1342.97 36.129; 1343.65 36.048; 1344.32 35.054; 1345.00 34.871; 1345.68 33.935;
        1346.35 32.876; 1347.03 31.694; 1347.70 30.699; 1348.38 28.790; 1350.27 27.688;
        1350.95 27.419; 1351.62 27.339; 1352.57 27.339
    ],
    1565 => [
        1280.81 1.935; 1284.32 1.290; 1285.14 2.339; 1286.22 1.452; 1286.89 1.613;
        1287.70 2.500; 1288.51 1.694; 1289.32 2.500; 1290.14 2.661; 1290.95 1.935;
        1291.76 3.065; 1292.57 2.016; 1293.24 2.097; 1293.92 2.097; 1294.73 2.097;
        1295.41 2.258; 1296.08 2.419; 1296.76 2.339; 1297.43 2.419; 1298.11 2.500;
        1298.78 2.661; 1299.46 2.661; 1300.14 3.145; 1300.81 2.823; 1301.49 3.145;
        1302.16 3.145; 1302.84 3.145; 1303.51 3.306; 1304.19 3.452; 1304.86 3.548;
        1305.54 4.194; 1306.22 4.435; 1306.89 4.597; 1307.57 5.161; 1308.24 5.565;
        1308.92 5.887; 1309.59 6.935; 1310.27 7.419; 1310.95 7.984; 1311.62 9.247;
        1312.30 9.677; 1312.97 10.081; 1313.65 10.968; 1314.32 11.492; 1315.00 12.258;
        1315.68 12.823; 1316.35 13.306; 1317.03 13.978; 1317.70 15.403; 1318.38 16.613;
        1319.05 17.823; 1319.73 19.247; 1320.41 19.597; 1321.08 20.081; 1321.76 20.565;
        1322.43 20.403; 1323.11 20.403; 1323.78 21.559; 1324.46 22.016; 1325.14 22.849;
        1325.81 23.190; 1326.49 24.476; 1327.16 24.919; 1327.84 24.516; 1328.51 24.355;
        1329.19 23.387; 1329.86 23.145; 1330.54 23.387; 1331.35 23.952; 1332.16 24.516;
        1332.97 25.645; 1333.92 25.484; 1334.59 25.766; 1335.27 28.355; 1335.95 30.242;
        1336.62 32.137; 1337.30 33.952; 1337.97 35.625; 1338.65 36.855; 1339.32 39.548;
        1340.00 41.008; 1340.68 44.161; 1341.35 45.226; 1342.03 44.919; 1342.70 45.847;
        1343.38 48.145; 1344.05 48.145; 1344.73 48.226; 1345.41 48.226; 1346.08 47.258;
        1346.76 44.677; 1347.43 43.024; 1348.11 39.452; 1348.78 37.285; 1349.46 36.129;
        1350.14 33.790; 1351.08 30.452; 1351.76 27.500; 1352.43 27.016; 1353.11 26.613
    ],
    1580 => [
        1265.00 0.484; 1265.81 1.452; 1266.62 0.484; 1268.24 1.290; 1269.19 1.290;
        1271.22 1.613; 1273.24 1.774; 1279.19 3.065; 1294.86 0.968; 1295.95 1.935;
        1296.89 1.210; 1297.70 2.097; 1298.78 1.290; 1299.46 1.452; 1300.41 1.452;
        1301.08 1.694; 1301.89 2.581; 1303.24 1.774; 1304.59 1.774; 1305.27 1.935;
        1306.22 1.935; 1307.16 1.935; 1307.84 1.935; 1308.78 1.935; 1309.46 1.935;
        1310.54 1.935; 1311.49 2.016; 1312.16 2.097; 1312.97 2.177; 1313.65 2.419;
        1314.32 2.419; 1315.00 2.742; 1315.68 3.226; 1316.35 3.306; 1317.03 3.710;
        1317.70 4.839; 1318.51 6.000; 1319.19 7.500; 1319.86 8.817; 1320.54 9.516;
        1321.22 10.699; 1321.89 11.210; 1322.57 11.452; 1323.24 12.097; 1323.92 13.387;
        1324.59 13.952; 1325.27 15.161; 1325.95 16.411; 1326.62 18.251; 1327.30 23.992;
        1327.97 19.839; 1328.65 20.081; 1329.32 20.645; 1330.00 21.048; 1330.68 21.532;
        1331.35 22.823; 1332.03 23.306; 1332.70 23.710; 1333.38 24.677; 1334.05 23.817;
        1334.73 22.581; 1335.41 23.548; 1336.08 23.710; 1336.76 23.629; 1337.43 23.499;
        1338.11 22.145; 1338.78 21.694; 1339.46 21.048; 1340.14 21.129; 1340.81 21.694;
        1341.49 19.758; 1342.16 18.952; 1342.84 19.731; 1343.51 20.161; 1344.19 20.968;
        1344.86 21.210; 1345.54 22.129; 1346.22 22.742; 1346.89 23.306; 1347.57 24.194;
        1348.24 26.935; 1348.92 28.065; 1349.59 28.871; 1350.27 31.048; 1350.95 32.548;
        1351.62 32.500; 1352.30 33.105; 1352.97 33.683; 1353.65 34.274; 1354.32 34.355;
        1355.00 34.355
    ],
    1617 => [
        1263.24 0.161; 1263.92 0.242; 1264.59 0.161; 1265.27 0.161; 1265.95 0.645;
        1266.62 0.161; 1267.30 0.161; 1267.97 0.161; 1268.65 0.645; 1269.32 0.161;
        1270.00 0.242; 1270.68 0.161; 1271.35 0.161; 1272.03 0.726; 1272.70 0.323;
        1273.51 0.484; 1274.19 0.403; 1274.86 0.403; 1275.54 0.403; 1276.22 0.403;
        1276.89 0.403; 1277.57 0.403; 1278.24 0.484; 1278.92 0.565; 1279.59 0.645;
        1280.27 0.726; 1280.95 0.806; 1281.62 0.968; 1282.30 0.645; 1282.97 0.726;
        1283.65 0.726; 1284.32 0.645; 1285.00 0.887; 1285.95 0.968; 1287.84 0.887;
        1289.59 0.806; 1290.27 1.060; 1290.95 0.806; 1291.62 0.726; 1292.43 0.726;
        1293.11 0.645; 1293.78 0.645; 1294.46 0.645; 1295.14 0.726; 1295.81 0.726;
        1296.49 0.726; 1297.16 0.726; 1297.84 0.806; 1298.51 0.887; 1299.19 0.645;
        1299.86 0.726; 1300.54 0.806; 1301.22 0.887; 1301.89 1.048; 1302.57 1.048;
        1303.24 0.968; 1303.92 1.048; 1304.59 1.129; 1305.27 1.371; 1305.95 1.452;
        1306.62 1.532; 1307.30 1.452; 1307.97 1.452; 1308.65 1.452; 1309.32 1.371;
        1310.00 1.290; 1310.68 1.274; 1311.35 1.210; 1312.03 1.048; 1312.70 0.968;
        1313.38 0.887; 1314.05 0.968; 1314.73 0.968; 1315.41 0.806; 1316.08 0.726;
        1316.76 0.806; 1317.57 0.887; 1318.24 1.129; 1318.92 0.860; 1319.73 1.290;
        1320.41 1.532; 1321.08 1.532; 1321.76 1.532; 1322.43 1.452; 1323.11 1.371;
        1323.78 1.532; 1324.46 1.613; 1325.14 1.694; 1325.81 1.694; 1326.49 1.855;
        1327.16 2.177; 1327.84 2.177; 1328.51 2.177; 1329.19 2.258; 1329.86 2.419;
        1330.54 2.581; 1331.22 2.581; 1331.89 2.661; 1332.57 2.661; 1333.24 2.823;
        1333.92 2.742; 1334.59 2.500; 1335.27 2.661; 1335.95 2.742; 1336.62 2.903;
        1337.30 3.065; 1337.97 2.823; 1338.78 2.903; 1339.46 3.065; 1340.14 3.226;
        1340.81 3.710; 1341.49 3.710; 1342.16 3.871; 1342.84 4.516; 1343.51 4.731;
        1344.19 5.000; 1344.86 5.251; 1345.54 6.048; 1346.22 6.774; 1346.89 7.177;
        1347.57 7.339; 1348.24 8.468; 1348.92 8.952; 1349.59 9.194; 1350.27 9.919;
        1350.95 10.242; 1351.62 10.161; 1352.43 10.371; 1353.11 10.645; 1353.78 10.645
    ],
);

# ╔═╡ 7c4fde1a-d1f7-56a7-8363-d00b5d44a7ad
begin
    FIG1A_PUMPS_NM = (1530, 1550, 1565, 1580, 1617)
    P_FIG1A = 1.603e-3    # 2.05 dBm launch power
    L_FIG1A = 25e3        # 25-km SMF-28
    fib25 = fiber_straight(L_FIG1A)
    λq_grid_1a = collect(1260.0:1.0:1360.0)

    nothing
end

# ╔═╡ 49e8b436-e04f-5291-8c48-1ea4096b130a
let
    colors = [:steelblue, :firebrick, :darkorange, :purple, :seagreen]
    p = plot(yscale=:log10, legend=:topleft, xlabel="Quantum wavelength (nm)",
             ylabel="Noise (kcps/mW/nm)", title="Raman noise by pump wavelength",
             yticks=([0.1, 1, 10, 100, 1000], ["0.1", "1", "10", "100", "1000"]))
    for (pump, col) in zip(FIG1A_PUMPS_NM, colors)
        data = FIG1A_MEASURED[pump]
        scatter!(p, data[:,1], data[:,2]; ms=2.4, msw=0, color=col, label="$pump nm")
        if pump <= SILICA_KERR_MAX_NM
            density = [sprs_density_kcps_per_mW_nm(fib25, pump*1e-9, q*1e-9,
                        L_FIG1A, :forward, P_FIG1A) for q in λq_grid_1a]
            plot!(p, λq_grid_1a, GAIN_CORRECTION .* density; color=col, lw=2, label=false)
        end
    end
    p
end

# ╔═╡ 8b6369f7-7fe9-5ab0-aa31-d9ce5dfb4e35
Markdown.parse(raw"""
### 2023 · Eleven pump lines over 47.9 km

Figure 2(b) uses 16 O-band detection channels and 11 C-band pump lines. Split the total
launch power evenly among the pump lines and add the detected count rates over a 50 GHz
receiver bandwidth. A total is shown only where the model covers all eleven lines. The
symbols are measurements and the curves use the same −14.2 dB correction as above.
""")

# ╔═╡ ff2baadc-5041-5892-b45c-74fdb49c6431
FIG2B_MEASURED = Dict(
    :p14 => [
        1282.01 0.859; 1285.02 1.089; 1286.99 1.102; 1289.00 1.336; 1290.99 1.679;
        1293.00 2.038; 1295.01 2.200; 1296.99 2.448; 1303.00 3.666; 1304.99 5.018;
        1306.98 6.787; 1308.99 8.100; 1310.99 9.478; 1312.98 11.849; 1314.98 13.673;
        1317.98 15.249
    ],
    :p162 => [
        1282.01 1.829; 1285.01 2.214; 1287.00 2.308; 1289.00 2.484; 1291.00 3.041;
        1293.00 3.711; 1295.00 3.965; 1297.00 4.607; 1302.99 6.245; 1304.99 8.445;
        1306.98 11.526; 1308.98 13.677; 1310.99 15.941; 1312.98 19.820; 1314.98 23.164;
        1317.98 24.694
    ],
    :p181 => [
        1282.01 3.247; 1285.00 3.764; 1287.00 3.838; 1288.99 4.157; 1290.99 5.050;
        1293.00 5.806; 1294.99 6.231; 1297.00 7.480; 1302.99 9.923; 1304.99 13.548;
        1306.98 18.020; 1308.99 21.715; 1310.99 25.079; 1312.98 30.600; 1314.98 36.005;
        1317.98 38.185
    ],
);

# ╔═╡ 6fb2566e-9f9c-5fc4-a20c-23fb600ec426
begin
    L_FIG2B = 47.9e3
    BW_FIG2B = 50e9   # 50-GHz receiver filters
    pump_lines_2b = collect(range(1549.0, 1565.0; length=11)) .* 1e-9
    fib2b = fiber_straight(L_FIG2B)

    function fig2b_rate_kcps(λq_nm, P_total_dBm)
        P_total_W = 10.0^(P_total_dBm / 10) * 1e-3
        P_line = P_total_W / 11
        λq = λq_nm * 1e-9
        total = sum(λp -> sprs_counts_per_s(fib2b, λp, λq, L_FIG2B, :forward, P_line, BW_FIG2B),
                    pump_lines_2b)
        return total / 1e3
    end

    channels_2b = [1282.0,1285.0,1287.0,1289.0,1291.0,1293.0,1295.0,1297.0,
                   1303.0,1305.0,1307.0,1309.0,1311.0,1313.0,1315.0,1318.0]
    powers_2b = [(14.0,:p14,:steelblue), (16.2,:p162,:purple), (18.1,:p181,:firebrick)]


    nothing
end

# ╔═╡ 5038e696-74a5-5efd-8260-db0fb409040c
let
    p = plot(yscale=:log10, xlabel="Quantum channel (nm)", ylabel="Noise rate (kcps)",
             title="Raman counts from an eleven-line pump", legend=:topleft)
    for (power, key, col) in powers_2b
        data = FIG2B_MEASURED[key]
        scatter!(p, data[:,1], data[:,2]; color=col, marker=:diamond, ms=4,
                 label="$(power) dBm")
        rates = GAIN_CORRECTION .* fig2b_rate_kcps.(channels_2b, power)
        plot!(p, channels_2b, rates; color=col, lw=2, label=false)
    end
    p
end

# ╔═╡ c7a85a1f-d7f4-508b-943e-d499124e7d03
let
    mw(dBm) = 10.0^(dBm/10)
    slope(i) = 1e3 * (FIG2B_MEASURED[:p181][i,2] - FIG2B_MEASURED[:p14][i,2]) /
               (mw(18.1) - mw(14.0))
    (; measured_1313_cps_mW=slope(14), paper_1313=474.2,
       measured_1287_cps_mW=slope(3), paper_1287=62.1)
end

# ╔═╡ e74bbe24-cdee-5434-9c17-929d107fe7f3
Markdown.parse(raw"""
### Where the Raman calculation applies

Sweep pump and quantum wavelengths. Gray cells are outside the response model and are
excluded from the minimum. The color scale shows log₁₀ of the uncorrected noise density in
kcps/mW/nm. The 2023 paper explores whether telecom wavelength engineering minimizes
noise. The cutoff excludes part of its search region, so this model cannot establish a
global minimum.
""")

# ╔═╡ 81e4f145-5f84-56ee-9ee1-8dd6d1fc78b2
begin
    λq_sweep_1c = collect(1260.0:5.0:1360.0)
    λp_sweep_1c = collect(1530.0:5.0:1599.0)   # capped just under the Kerr-index limit
    grid_1c = [sprs_density_kcps_per_mW_nm(fib25, λp*1e-9, λq*1e-9, L_FIG1A, :forward, P_FIG1A)
               for λq in λq_sweep_1c, λp in λp_sweep_1c]


    minimum_index = argmin(skipmissing(grid_1c))
    (; outside_percent=100count(ismissing, grid_1c)/length(grid_1c),
       minimum_quantum_nm=λq_sweep_1c[minimum_index[1]],
       minimum_pump_nm=λp_sweep_1c[minimum_index[2]], density=grid_1c[minimum_index])
end

# ╔═╡ 2d6f33eb-6ea6-59a6-bffd-c17e5b417b47
heatmap(λp_sweep_1c, λq_sweep_1c, log10.(coalesce.(grid_1c, NaN));
        xlabel="Pump wavelength (nm)", ylabel="Quantum wavelength (nm)",
        title="Forward Raman scattering over 25 km", color=:viridis,
        background_color_inside=:lightgray)

# ╔═╡ 1d41b88d-71c3-59cf-9e49-2dc3c0bab8bb
Markdown.parse(raw"""
### 2024 · Noise versus classical launch power

The upper panel shows the modeled photon flux from each spool for a 1547.32 nm pump
launched into that spool and a 60 pm band at 1290 nm. The lower panel shows the two
detector slopes reported in Fig. 2(a). Each detector receives light from both spools
through a 50:50 coupler. The worked example *Raman noise when quantum and classical
signals share a fiber* applies the receiver losses to compare predicted and measured
detector counts.
""")

# ╔═╡ ecfebba1-40d1-5df2-a7c5-8bd24f98b8d3
begin
    L_forward, L_backward = 15.2e3, 15.0e3
    λpump_2024 = 1547.32e-9
    λq_2024 = 1290e-9
    bw_2024 = u.c * 60e-12 / λq_2024^2   # 60-pm FBG FWHM -> Hz
    fib_forward = fiber_straight(L_forward)
    fib_backward = fiber_straight(L_backward)

    Pcl_range = collect(1.0:5.0:150.0) .* 1e-3
    forward_flux_per_mW = sprs_counts_per_s(fib_forward, λpump_2024, λq_2024, L_forward,
                                            :forward, 1e-3, bw_2024; η = 1.0)
    backward_flux_per_mW = sprs_counts_per_s(fib_backward, λpump_2024, λq_2024, L_backward,
                                             :back, 1e-3, bw_2024; η = 1.0)
    (; forward_flux_per_mW, backward_flux_per_mW)
end

# ╔═╡ e4f0bd54-6942-53ef-bc9d-235b95dddb6f
let
    power = 1e3 .* Pcl_range
    rates = plot(power, forward_flux_per_mW .* power ./ 1e3; label="Forward, 15.2 km",
                 lw=2, ylabel="Photon flux (10³/s)", xlabel="Power into spool (mW)",
                 title="Modeled copolarized flux at the fiber output", legend=:topleft)
    plot!(rates, power, backward_flux_per_mW .* power ./ 1e3; label="Backward, 15.0 km",
          lw=2)
    measured = plot(power, 0.0790 .* power; label="D1", lw=2, ylabel="Rate (kcps)",
                    xlabel="Classical launch power (mW)", title="Measured detector slopes",
                    legend=:topleft)
    plot!(measured, power, 0.0979 .* power; label="D2", lw=2)
    plot(rates, measured; layout=(2, 1), size=(720, 600))
end

# ╔═╡ 8c7d7108-cdb1-5594-be04-f9c4a1afbf4a
Markdown.parse(raw"""
### 2024 · Near and far quantum channels

Keep the classical pump fixed and place a hypothetical quantum channel in the C/L bands.
Compare it to the actual O-band channel at 1290 nm. The vertical difference gives the
relative noise at the same launch power.
""")

# ╔═╡ b5b26a00-4df0-5c24-9d43-98fc9e273ba3
begin
    λq_near_nm = collect(1548.0:2.0:1620.0)   # C-band quantum channel, ordinary WDM spacing
    λq_far_nm  = 1290.0                        # thomas2024's actual O-band channel
    P_2b = 0.074                                # 74 mW, thomas2024's teleportation-fidelity power
    I_2b = P_2b / mode_area_eff(XS7, λpump_2024, Tref7)

    dBcHz_near = [nl_intensity(:raman, fib_forward, u.c/λpump_2024,
                               u.c/λpump_2024 - u.c/(λ*1e-9), :forward, L_forward, I_2b;
                               model=:hc) for λ in λq_near_nm]
    dBcHz_far  = nl_intensity(:raman, fib_forward, u.c/λpump_2024,
                              u.c/λpump_2024 - u.c/(λq_far_nm*1e-9), :forward, L_forward, I_2b;
                              model=:hc)

    worst_near = maximum(dBcHz_near)

    (; far_dBc_Hz=dBcHz_far, largest_gap_dB=worst_near-dBcHz_far,
       linear_ratio=10^((worst_near-dBcHz_far)/10))
end

# ╔═╡ 8aca1b6b-4661-516d-a5a4-c89e087b94a9
let
    p = plot(λq_near_nm, dBcHz_near; lw=2, marker=:circle, ms=3, label="Near-pump channels",
             xlabel="Quantum wavelength (nm)", ylabel="Noise density (dBc/Hz)",
             title="Near-pump noise relative to the O-band channel", legend=:right)
    hline!(p, [dBcHz_far]; ls=:dash, lw=2, label="1290 nm reference")
end

# ╔═╡ a442a0ef-e588-5a80-8706-7455b5dc7f43
Markdown.parse(raw"""
### Reading the Raman comparisons

The four modeled pump wavelengths in the 2023 spectrum follow the rise in measured counts
with quantum wavelength. With the shared −14.2 dB offset, the eleven-line calculation
gives about half the measured counts at 1318 nm for each launch power. At 1282 nm
all eleven pumps fall beyond the modeled Raman offset range.

In the 2024 measurement, D2 records more counts per milliwatt than D1. The authors
attribute this difference to unequal efficiencies after the coupler. The final plot
compares channel placement at fixed pump wavelength and shows the lower noise in the
O-band channel.

The near-pump and O-band comparison uses the raw model. The 40 THz response cutoff and
the 1600 nm pump limit bound the range of channels it can compare.
""")

# ╔═╡ Cell order:
# ╟─182da2ad-13a7-5c48-8708-673998019b7d
# ╠═2b61269e-f129-5b8a-9552-d21513b2d34e
# ╟─14900fdc-395d-5bd7-ae4e-71597b52b13d
# ╠═361cc27b-613a-5cb2-a871-e7ef5b8463dc
# ╟─2f9f79bd-4569-5456-b245-6b237297bf49
# ╠═0f786819-868c-591f-9a2e-578a1ca85b94
# ╟─4fa3add3-8bfa-5236-b3d9-c3dbce5ebc43
# ╠═3e9e706e-76da-5c5c-8688-568bb82aedcb
# ╠═354d2ffa-1a89-5514-9474-ab192c9445f9
# ╠═6a6090ce-6456-5568-8343-48ab2ac1124c
# ╠═2b280d40-06e2-500d-b0ef-ccb66d3081e6
# ╟─1b77cd4c-f362-5b35-8086-96657d31da07
# ╠═8fe07598-e5a7-5efc-89e9-46789b7d3558
# ╠═cee0defb-f0c0-5009-9d2f-597207972464
# ╠═f835b3e6-ad55-5922-938c-17c51f83120d
# ╠═12350f0e-57b6-50d4-9385-d0c1569c5b61
# ╟─40229c75-6c02-5a90-890d-e2de522ad3bf
# ╟─10c95a98-6125-54cf-bf16-d99ec5871d07
# ╟─6dfcd43d-d906-5c1c-9cf6-ef9a8d62134f
# ╠═783817d7-1444-5d1c-b134-c8cbb7b3472b
# ╠═d263790a-de32-5d26-95d5-4a6bfcae116d
# ╟─1ddc3447-dfef-5383-959b-2ae25e286006
# ╠═0571eacf-7263-509e-a4fc-2243097658bd
# ╠═0d18af0b-239a-5d1f-8fb4-4e3168074bf6
# ╟─5740a4b6-9f58-53e7-ba32-cab7f3bb6ebe
# ╠═5b497159-cf3c-5bd3-bbd1-d26eeb5011bf
# ╟─647e1175-3d84-500e-a527-a66ad5351444
# ╠═af3585bb-5555-59b4-9a95-3d0689cae68c
# ╟─9a137cd5-1495-5dfa-8a9d-9b21652ff3cd
# ╟─31a513cb-e1e3-5f02-90c7-b2011cc47bcb
# ╠═fc041546-757d-5710-8ef4-00f5851eed64
# ╠═49bfffbd-e4f8-51dd-a278-c6e9600c9e09
# ╟─c78690a7-18a1-5cc5-b6ab-8013fd8df61a
# ╟─3f9dc8e3-6749-5cea-8480-bef1ac30dda0
# ╠═a928c815-814b-5a70-a6bc-9499afde17fb
# ╠═a3e15f8a-ace5-583f-8f07-cde750f4c457
# ╠═d470b43e-5b4b-5854-9a4a-f84b50260126
# ╟─63b761bc-7db5-52f4-bd65-d9ec45eac139
# ╠═b26e874f-e721-50f8-924e-7f9871e9b4f6
# ╠═53a946f3-6182-5d88-b120-7eb94a7e28c0
# ╟─8db25727-934d-5914-9246-66ed7059d36c
# ╠═aa8ca754-4f12-55b1-a621-d7e72be68580
# ╟─894f2fa4-36f7-5f17-9bad-1f8db6ef17bb
# ╠═bf6a8d0f-23b1-58d9-b0f2-1075f6152e2c
# ╠═3a24dfb6-9797-517c-964d-4681750ad3e5
# ╟─8351f599-3aec-5ddd-bdce-5f6d374f144e
# ╠═c769464a-6788-5a6f-aab0-fee8305b0add
# ╟─95d77e84-471b-56a1-a156-b673aed531aa
# ╠═39bd1c3d-2747-50c0-86f7-396fc28a85c6
# ╠═63ff76f8-0c2c-54cf-a752-6310995c93c9
# ╟─16298338-fc8b-5718-aea4-36d3b527d581
# ╠═0401a55c-6cc3-5c0f-b088-dd623cc42cf1
# ╟─b80d5889-dea3-52ab-b0b0-763f29e4f0e7
# ╟─eaff5c33-682d-59f7-81c4-a812083beab9
# ╠═6404acc9-28aa-56e7-ab6e-e053cb319c26
# ╟─2d2b9055-e54b-57ad-aeb3-9174b4bf381a
# ╠═185a8e4b-1afe-584a-9cb6-2e8a5b5e0e3c
# ╟─962ac54f-7a5e-5913-9375-d664c79e6d80
# ╠═6fe56cbf-4445-55f8-a47f-56ed071cd2d9
# ╟─8239981e-bb05-5d5f-8f8b-3366c05073c6
# ╟─f83c889a-88e4-578a-b6e5-75678956f3c5
# ╟─7a9e5ed5-4eeb-5e01-b872-9d893b5e34af
# ╠═161f9e70-7dc4-5299-b5b6-e65e6e4b04fe
# ╟─346b071b-fbba-550e-b535-dc0f27697e8a
# ╠═d232b379-fbba-5c5b-abbe-c32574e26f04
# ╟─bccec1ab-c7e2-5e2c-97dd-6c349e212b72
# ╠═c256424b-09a1-544c-8fb7-6550faf6968e
# ╠═5c07ed67-8ca8-5a32-80b5-2c82c2367a17
# ╟─3d4bd861-cfd9-5c9f-9fac-41cd5bb84987
# ╟─5c46586e-f1bb-5675-942c-2d4c4f474cfa
# ╟─94136f09-fbc5-52e7-8c03-7e9131276518
# ╠═f283c370-3437-5794-bbf8-40ccdefba6ba
# ╠═bcbf748b-9206-577b-8c9c-37a17ffd85ba
# ╟─537ccc60-a5df-519f-8658-520438235fee
# ╟─d76cebf5-379c-5116-a05f-30101acec549
# ╟─c5f648f3-6869-5a14-a33f-2c03bfdf0200
# ╠═f55c0abe-4419-595b-b4cc-ffb89cbf3707
# ╟─ae1b39b0-f34c-5de1-a7b0-375662fe8563
# ╠═8f0d8d2a-28a5-5e63-aeaf-a6f1647ddd69
# ╠═7c4fde1a-d1f7-56a7-8363-d00b5d44a7ad
# ╠═49e8b436-e04f-5291-8c48-1ea4096b130a
# ╟─8b6369f7-7fe9-5ab0-aa31-d9ce5dfb4e35
# ╠═ff2baadc-5041-5892-b45c-74fdb49c6431
# ╠═6fb2566e-9f9c-5fc4-a20c-23fb600ec426
# ╠═5038e696-74a5-5efd-8260-db0fb409040c
# ╠═c7a85a1f-d7f4-508b-943e-d499124e7d03
# ╟─e74bbe24-cdee-5434-9c17-929d107fe7f3
# ╠═81e4f145-5f84-56ee-9ee1-8dd6d1fc78b2
# ╠═2d6f33eb-6ea6-59a6-bffd-c17e5b417b47
# ╟─1d41b88d-71c3-59cf-9e49-2dc3c0bab8bb
# ╠═ecfebba1-40d1-5df2-a7c5-8bd24f98b8d3
# ╠═e4f0bd54-6942-53ef-bc9d-235b95dddb6f
# ╟─8c7d7108-cdb1-5594-be04-f9c4a1afbf4a
# ╠═b5b26a00-4df0-5c24-9d43-98fc9e273ba3
# ╠═8aca1b6b-4661-516d-a5a4-c89e087b94a9
# ╟─a442a0ef-e588-5a80-8706-7455b5dc7f43
# ╟─20c29c76-a851-5ee6-8886-d59b7ce9a6a8
