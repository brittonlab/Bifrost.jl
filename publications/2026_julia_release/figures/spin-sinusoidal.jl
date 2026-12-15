### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# ╔═╡ e7614992-ad3b-52c3-a919-20a748685ab9
begin
    # Code of your own needs only `using Bifrost` and the packages it calls, such as
    # Plots. The environment and the helper files set up here serve the paper.
    # Draw every figure without opening a window, whatever the shell sets.
    include(joinpath(@__DIR__, "..", "..", "tools", "headless.jl"))
    import Pkg
    # Run in the paper's Julia environment, the folder above: Bifrost at the commit the
    # paper cites, and every package loaded below.
    Pkg.activate(joinpath(@__DIR__, ".."))
    Pkg.instantiate()
    using Bifrost, LinearAlgebra, Printf, Plots
    # Each helper file defines one module, which include_module returns. A plain include
    # would define it in the notebook itself, where Pluto cannot redefine it on a re-run.
    include_module(file) = Base.include(Module(), joinpath(@__DIR__, file))
    # The figures' shared style: Plots defaults, panel labels, SVG drawing helpers.
    FigureCommon = include_module("figure-common.jl")
    using .FigureCommon
    # The paper's figures, or the folder named on the command line.
    figure_dir = isempty(ARGS) ? normpath(@__DIR__, "..", "paper", "figures") : only(ARGS)
end

# ╔═╡ 47b2c2ea-7add-5cc5-b8f5-4dbc99bf5f15
md"""
# Sinusoidal spin

This notebook makes Fig. `fig:spin-sin` of the Bifrost.jl paper, `spin-sinusoidal.pdf`, and
prints the numbers Sec. `sec:demos:spin-basic` quotes. A fiber spun as
``ξ(s) = A \sin(ps)``, with period ``Λ = 2π/p``, is predicted to grow its DGD, for
lengths much longer than the period, at the rate ``ρ = |J_0(2A/p)|`` relative to the
unspun fiber when the spin is fast. Bifrost.jl integrates the sinusoidal profile directly.

Open the notebook in Pluto, or run it headless from the repository root:

```
julia publications/2026_julia_release/figures/spin-sinusoidal.jl [output folder]
```

The figure goes to the publication’s `paper/figures` directory unless an output folder
is given.
"""

# ╔═╡ 3e96d237-406e-5863-9073-b2996a8eb896
begin
    λ_m = 1550e-9
    T_ref_K = 297.15
    # The fiber of the spin figures: SMF-28 with an elliptical core, beat length 5.1 m.
    cross_section = SMF28(; ellipticity_axis_ratio = 1.01)
    # 1 µrad on J and 1e-4 fs on the DGD, far below the smallest DGD plotted (~0.01 fs).
    budgets = OutputBudgets(; J = 1e-6, J_dw = 1e-19)
    J0_first_zero = 2.404825557695773
end

# ╔═╡ 3af73315-9057-58f7-b1b7-8ca2c810bcb1
md"""
## A straight spun fiber

A straight fiber ends along ``+x`` at its lab port, so `labframe!` adds no connector. Its
`spin` is absent for an unspun fiber, a rate in rad/m, or the named sinusoidal form
``ξ(s) = \mathrm{offset} + \mathrm{amplitude} \cdot \sin(\mathrm{wavenumber} \cdot s +
\mathrm{phase})``. One meter of the unspun fiber gives its birefringence ``Δβ`` and
``\partial_\omega Δβ``.
"""

# ╔═╡ fd037dab-4e68-51d3-9dea-cab2a94bf0f9
unspun_meter = let
    path = PathModel()
    straight!(path; length = 1.0)
    labframe!(path; point = (1.0, 0.0, 0.0))
    model = FiberModel(path; cross_section, T_ref_K)
    fiber = solve(model)
    problem = PropagationProblem(fiber, λ_m; quantities = (:J, :J_dw))
    solve(problem; budgets)
end

# ╔═╡ 0a14b479-16ea-5740-a67e-4da6852675a2
begin
    Δβ = phase_differential(unspun_meter.J)                      # rad/m
    ∂ωΔβ = dgd(unspun_meter.J, unspun_meter.J_dw)                # s/m
    @printf("Δβ = %.5f rad/m, ∂ωΔβ = %.5f fs/m\n", Δβ, ∂ωΔβ * 1e15)
end

# ╔═╡ 4a17bd64-dcdd-5aea-ac60-fa2837233bef
md"""
## The Floquet growth rate

The spin profile is given by its spin-angle swing ``2A/p`` and its period ``Λ = 2π/p``,
so its amplitude is ``A = (2A/p) \cdot p/2``.

At ``s = nΛ`` the spin phase returns to zero, so ``J(nΛ) = M^n`` with ``M = J(Λ)``. The
eigenphase difference ``ψ`` of ``M`` adds up period by period, so the DGD grows by
``\partial_\omega ψ`` per period. From ``\mathrm{tr}\,M = 2\cos(ψ/2)``,
``\partial_\omega ψ = -\mathrm{Re}\,\mathrm{tr}(\partial_\omega M) / \sin(ψ/2)``. The
growth rate relative to the unspun fiber is then ``ρ = |\partial_\omega ψ| / (Λ
\partial_\omega Δβ)``, from a single period of fiber.
"""

# ╔═╡ ee348a08-91a7-59c4-872c-96b91c70c2a3
# J₀(x) = (1/π)∫₀^π cos(x sin t) dt; the midpoint rule is spectrally accurate for this
# smooth periodic integrand.
besselj0(x; n = 200) = sum(cos(x * sin((k - 0.5) * π / n)) for k in 1:n) / n

# ╔═╡ 9bfaf750-8f07-554c-ab91-7158e6c320a7
periods_m = (0.25, 1.0, 4.0)

# ╔═╡ beae4bfa-b770-50f5-ba8b-e07bd446cccb
swings_a_rad = range(0, 9; length = 181)

# ╔═╡ cd65fd87-899f-5777-8c5c-de3e13de8a4d
begin
    ρ_a = Dict()
    for period_m in periods_m
        ρ_a[period_m] = Float64[]
        for swing_rad in swings_a_rad
            p = 2π / period_m
            spin = (offset = 0.0, amplitude = swing_rad * p / 2, wavenumber = p,
                    phase = 0.0)
            path = PathModel()
            straight!(path; length = period_m)
            labframe!(path; point = (period_m, 0.0, 0.0))
            model = FiberModel(path; cross_section, T_ref_K, spin)
            fiber = solve(model)
            problem = PropagationProblem(fiber, λ_m; quantities = (:J, :J_dw))
            solution = solve(problem; budgets)
            ψ = 2acos(clamp(real(tr(solution.J)) / 2, -1, 1))
            ψ_dω = -real(tr(solution.J_dw)) / sin(ψ / 2)
            push!(ρ_a[period_m], abs(ψ_dω) / (period_m * ∂ωΔβ))
        end
    end
end

# ╔═╡ aa843a6e-5a82-5c8f-bc59-5a7a50300d01
begin
    # The Floquet rate at the profiles quoted below, computed as for panel (a).
    ρ_quoted = Dict()
    for (swing_rad, period_m) in ((J0_first_zero, 0.25), (J0_first_zero, 1.0),
                                  (J0_first_zero, 4.0), (1.2, 0.25), (1.2, 1.0))
        p = 2π / period_m
        spin = (offset = 0.0, amplitude = swing_rad * p / 2, wavenumber = p,
                phase = 0.0)
        path = PathModel()
        straight!(path; length = period_m)
        labframe!(path; point = (period_m, 0.0, 0.0))
        model = FiberModel(path; cross_section, T_ref_K, spin)
        fiber = solve(model)
        problem = PropagationProblem(fiber, λ_m; quantities = (:J, :J_dw))
        solution = solve(problem; budgets)
        ψ = 2acos(clamp(real(tr(solution.J)) / 2, -1, 1))
        ψ_dω = -real(tr(solution.J_dw)) / sin(ψ / 2)
        ρ_quoted[(swing_rad, period_m)] = abs(ψ_dω) / (period_m * ∂ωΔβ)
    end
end

# ╔═╡ 5c1b7e0a-2f43-4d0e-9a51-7c3e2b9d6f18
for period_m in periods_m
    deviation = maximum(abs.(ρ_a[period_m] .- abs.(besselj0.(swings_a_rad))))
    @printf("Λ = %4.2f m (p/Δβ = %5.2f): max |ρ - |J₀|| = %.3f; ", period_m,
            2π / period_m / Δβ, deviation)
    @printf("ρ at first J₀ zero = %.2e\n", ρ_quoted[(J0_first_zero, period_m)])
end

# ╔═╡ a933407b-4596-5292-9cad-8b1594fa75ab
md"""
The Floquet rate against the DGD itself, at a length of many periods.
"""

# ╔═╡ 8532b099-43ea-556e-9238-c0e87c4eaeff
for (swing_rad, period_m) in ((1.2, 0.25), (J0_first_zero, 0.25), (1.2, 1.0))
    n_periods = round(Int, 1000 / period_m)
    length_m = n_periods * period_m
    p = 2π / period_m
    spin = (offset = 0.0, amplitude = swing_rad * p / 2, wavenumber = p, phase = 0.0)
    path = PathModel()
    straight!(path; length = length_m)
    labframe!(path; point = (length_m, 0.0, 0.0))
    model = FiberModel(path; cross_section, T_ref_K, spin)
    fiber = solve(model)
    problem = PropagationProblem(fiber, λ_m; quantities = (:J, :J_dw))
    solution = solve(problem; budgets)
    rate = dgd(solution.J, solution.J_dw) / (length_m * ∂ωΔβ)
    @printf("x = %.3f, Λ = %4.2f m: DGD(%g m)/(L ∂ωΔβ) = %.5f, Floquet ρ = %.5f\n",
            swing_rad, period_m, length_m, rate, ρ_quoted[(swing_rad, period_m)])
end

# ╔═╡ 5e94c255-d4ff-531b-b267-2aa3c77921de
md"""
## An independent route

`solve` integrates a spun fiber in the material frame. As a check routed independently of
that frame, the fiber's transported-frame generators `FiberPath.generator_K` and
`FiberPath.generator_Kω` are integrated directly, with the internal kernel of
`PathIntegral`.
"""

# ╔═╡ 7ea0142b-95a2-5fdf-a75c-9a6644b98f53
let
    deviations = Float64[]
    for (swing_rad, period_m) in ((1.2, 0.25), (J0_first_zero, 0.25), (3.0, 1.0))
        length_m = 10period_m
        p = 2π / period_m
        spin = (offset = 0.0, amplitude = swing_rad * p / 2, wavenumber = p,
                phase = 0.0)
        path = PathModel()
        straight!(path; length = length_m)
        labframe!(path; point = (length_m, 0.0, 0.0))
        model = FiberModel(path; cross_section, T_ref_K, spin)
        fiber = solve(model)
        K = FiberPath.generator_K(fiber, λ_m)
        K_ω = FiberPath.generator_Kω(fiber, λ_m)
        breaks = FiberPath.fiber_breakpoints(fiber)
        J, J_dω, _ = PathIntegral._propagate_piecewise_sensitivity(K, K_ω, breaks;
                                                                    verbose = false)
        problem = PropagationProblem(fiber, λ_m; quantities = (:J, :J_dw))
        solution = solve(problem; budgets)
        push!(deviations, abs(dgd(J, J_dω) / dgd(solution.J, solution.J_dw) - 1))
    end
    @printf("direct transported-frame integration: max relative DGD difference %.2e\n",
            maximum(deviations))
end

# ╔═╡ f7df797c-acaf-5234-b3b8-41d27c0c678b
md"""
## DGD against length

For ``Λ = 0.25`` m, the DGD of the unspun fiber, of a swing ``2A/p = 1.2``, and of a
swing at the first zero of ``J_0``.
"""

# ╔═╡ a7ffb26b-d4aa-5f73-8610-e06c97c71a82
period_b_m = 0.25

# ╔═╡ 82ba60b5-de1e-5adf-a9f5-6a801d093411
swings_b_rad = (0.0, 1.2, J0_first_zero)

# ╔═╡ 353d5c63-aff9-51f3-9c83-6bdfb5efa702
lengths_b_m = range(period_b_m, 30.0; step = period_b_m / 8)

# ╔═╡ 86df1c50-5eaf-551c-8a82-0c270df525cd
begin
    dgd_b_s = Dict()
    for swing_rad in swings_b_rad
        p = 2π / period_b_m
        if swing_rad == 0
            spin = nothing
        else
            spin = (offset = 0.0, amplitude = swing_rad * p / 2, wavenumber = p,
                    phase = 0.0)
        end
        dgd_b_s[swing_rad] = Float64[]
        for length_m in lengths_b_m
            path = PathModel()
            straight!(path; length = length_m)
            labframe!(path; point = (length_m, 0.0, 0.0))
            model = FiberModel(path; cross_section, T_ref_K, spin)
            fiber = solve(model)
            problem = PropagationProblem(fiber, λ_m; quantities = (:J, :J_dw))
            solution = solve(problem; budgets)
            push!(dgd_b_s[swing_rad], dgd(solution.J, solution.J_dw))
        end
    end
end

# ╔═╡ 6089a95f-74f3-5aaf-8b8f-95db6b79ae51
for swing_rad in swings_b_rad
    amplitude_rad_per_m = swing_rad * (2π / period_b_m) / 2
    @printf("(b) 2A/p = %.3f (peak rate %.2f turns/m): DGD(30 m) = %.3f fs, ", swing_rad,
            amplitude_rad_per_m / 2π, dgd_b_s[swing_rad][end] * 1e15)
    @printf("|J₀| L ∂ωΔβ = %.3f fs\n", abs(besselj0(swing_rad)) * 30 * ∂ωΔβ * 1e15)
end

# ╔═╡ 0f5e5741-b9cd-5f5a-ad34-0ce0f3503443
md"""
## Figure
"""

# ╔═╡ 43219609-de48-5142-be7b-2226f59d6a7d
fig = let
    figure_defaults!()
    colors = (palette(:default)[1], palette(:default)[2], palette(:default)[3])
    swings_line_rad = range(0, 9; length = 400)
    panel_a = plot(; xlabel = "\$2A/p\$", ylabel = "DGD growth rate \$\\rho\$ (norm.)",
                   title = "(a)", legend = :topright, ylims = (0, 1.05))
    plot!(panel_a, swings_line_rad, abs.(besselj0.(swings_line_rad)); color = :black,
          label = "\$|J_0(2A/p)|\$")
    for (color, period_m) in zip(colors, periods_m)
        plot!(panel_a, swings_a_rad, ρ_a[period_m]; color, linestyle = :dash,
              label = @sprintf("\$\\Lambda = %g\$ m", period_m))
    end
    panel_b = plot(; xlabel = "fiber length \$L\$ (m)", ylabel = "DGD (fs)",
                   title = "(b)", legend = :topleft)
    for (color, swing_rad) in zip((:black, colors[1], colors[2]), swings_b_rad)
        plot!(panel_b, lengths_b_m, dgd_b_s[swing_rad] .* 1e15; color,
              label = swing_rad == 0 ? "unspun" : @sprintf("\$2A/p = %.4g\$", swing_rad))
    end
    plot(panel_a, panel_b; layout = (2, 1), size = (340, 480), margin = 2Plots.mm)
end

# ╔═╡ b16d7aee-80d5-5deb-921e-7a493c126e71
begin
    mkpath(figure_dir)
    savefig(fig, joinpath(figure_dir, "spin-sinusoidal.pdf"))
    println("wrote ", joinpath(figure_dir, "spin-sinusoidal.pdf"))
end

# ╔═╡ Cell order:
# ╟─47b2c2ea-7add-5cc5-b8f5-4dbc99bf5f15
# ╠═3e96d237-406e-5863-9073-b2996a8eb896
# ╟─3af73315-9057-58f7-b1b7-8ca2c810bcb1
# ╠═fd037dab-4e68-51d3-9dea-cab2a94bf0f9
# ╠═0a14b479-16ea-5740-a67e-4da6852675a2
# ╟─4a17bd64-dcdd-5aea-ac60-fa2837233bef
# ╠═ee348a08-91a7-59c4-872c-96b91c70c2a3
# ╠═9bfaf750-8f07-554c-ab91-7158e6c320a7
# ╠═beae4bfa-b770-50f5-ba8b-e07bd446cccb
# ╠═cd65fd87-899f-5777-8c5c-de3e13de8a4d
# ╠═aa843a6e-5a82-5c8f-bc59-5a7a50300d01
# ╠═5c1b7e0a-2f43-4d0e-9a51-7c3e2b9d6f18
# ╟─a933407b-4596-5292-9cad-8b1594fa75ab
# ╠═8532b099-43ea-556e-9238-c0e87c4eaeff
# ╟─5e94c255-d4ff-531b-b267-2aa3c77921de
# ╠═7ea0142b-95a2-5fdf-a75c-9a6644b98f53
# ╟─f7df797c-acaf-5234-b3b8-41d27c0c678b
# ╠═a7ffb26b-d4aa-5f73-8610-e06c97c71a82
# ╠═82ba60b5-de1e-5adf-a9f5-6a801d093411
# ╠═353d5c63-aff9-51f3-9c83-6bdfb5efa702
# ╠═86df1c50-5eaf-551c-8a82-0c270df525cd
# ╠═6089a95f-74f3-5aaf-8b8f-95db6b79ae51
# ╟─0f5e5741-b9cd-5f5a-ad34-0ce0f3503443
# ╟─43219609-de48-5142-be7b-2226f59d6a7d
# ╠═b16d7aee-80d5-5deb-921e-7a493c126e71
# ╟─e7614992-ad3b-52c3-a919-20a748685ab9
