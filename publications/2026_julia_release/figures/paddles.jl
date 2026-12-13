### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# ╔═╡ 6c299848-3994-509a-8fef-f81555932d75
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
    using Bifrost, Distributions, LinearAlgebra, Printf, Random, Statistics, Plots
    # Each helper file defines one module, which include_module returns. A plain include
    # would define it in the notebook itself, where Pluto cannot redefine it on a re-run.
    include_module(file) = Base.include(Module(), joinpath(@__DIR__, file))
    # The figures' shared style: Plots defaults, panel labels, SVG drawing helpers.
    FigureCommon = include_module("figure-common.jl")
    using .FigureCommon
    # The Shi et al. solver and its wave-plate model.
    QQQHSolver = include_module("qqqh.jl")
    using .QQQHSolver
    # The paper's figures, or the folder named on the command line.
    figure_dir = isempty(ARGS) ? normpath(@__DIR__, "..", "paper", "figures") : only(ARGS)
end

# ╔═╡ f05f53db-fba3-5913-8073-ec5b7d6fc255
md"""
# Fiber paddles as a Q-Q-Q-H compensator

This notebook makes Fig. `fig:paddles` of the Bifrost.jl paper, `paddles.pdf`, and prints
the numbers Sec. `sec:demos:paddles` quotes. Shi et al. (arXiv:2607.17400) compensate a
link with a stack of four wave plates, Q-Q-Q-H, and give an algorithm that solves for the
plate angles. Here the plates are fiber paddles: loops of fiber whose bend birefringence
makes the retarder. Bifrost.jl models the paddles, the fiber between them, and its twist,
and the figure shows how well the wave-plate algorithm compensates them.

The algorithm, and the wave-plate model it solves, are in `qqqh.jl`, written out
independently of Bifrost.jl.

Open the notebook in Pluto, or run it headless from the repository root:

```
julia publications/2026_julia_release/figures/paddles.jl [output folder]
```

The figure goes to the publication’s `paper/figures` directory unless an output folder
is given.
"""

# ╔═╡ 3e879abd-0b16-532e-ab3b-acb5849d0d44
begin
    λ_m = 1550e-9
    T_paddles_K = 293.15                # where the controller is calibrated
    circular_core = SMF28()
    # 1e-8 rad on the Poincaré sphere. An error ε in the compensating rotation adds a
    # QBER of order ε², about 1e-16, far below the 0.01 % resolution of the QBERs
    # reported.
    budgets = OutputBudgets(; J = 1e-8)
end

# ╔═╡ c95b4d4f-c5f5-5381-bc89-dc12621d6688
md"""
## The paddle stack

Stock paddles: 56 mm loop diameter, with 3, 3, 3, and 6 loops in propagation order
``Q_+``, ``Q_1``, ``Q_2``, ``H``.
"""

# ╔═╡ adde12fb-e127-59dc-aae5-f23bf2e4b748
begin
    loop_radius_m = 0.028
    lead_m = 0.05                       # from each end clamp to the first or last paddle
    gap_m = 0.04                        # between neighboring paddles
    plate_kinds = [:Q, :Q, :Q, :H]
end

# ╔═╡ eb2b6a08-1f41-578f-b958-c8fb3345e228
md"""
Each paddle stack below is built the same way. Its four paddles sit at orientations
``a = (a_1, a_2, a_3, a_4)``, in rad, and it is clamped at orientation 0 at both ends.
Each paddle is a `bend!` of whole loops. Turning paddle ``k`` to ``a_k`` turns its loop
plane, and it twists each `straight!` span by the difference of the orientations at the
span's two ends; an untwisted stack has the same geometry without the twist. Where its
temperature matters, `MetaAdd(:T_K, ΔT_K)` sets the stack `ΔT_K` above `T_ref_K`; a
particle-valued `ΔT_K`, with its `uncertainty`, gives a particle-valued `J`.

Each `axis_angle` is measured from the frame the previous bend leaves, so paddle ``k``
takes ``a_k - a_{k-1}``. Whole loops return the fiber to ``+x``, so the Jones matrix is
already in the lab basis. No lab-frame connector is added, since heating lengthens the
fiber past any fixed point.
"""

# ╔═╡ 9323221f-b6ec-55f4-a35b-038d340fe4f2
md"""
The algorithm works on the Poincaré sphere, with the 3 × 3 rotation block of the Mueller
matrix, `mueller(J)[2:4, 2:4]`. A paddle at orientation ``a`` is a linear retarder with
its axis at ``θ = a + π/2`` (checked below), so the controller's angle ``θ`` sets the
paddle to ``a = θ - π/2``.
"""

# ╔═╡ 14be9a9d-0a81-5501-be7c-4e93987f8c03
md"""
## One paddle, one fiber

The retardance of one paddle of circular-core fiber, untwisted between its clamps.
"""

# ╔═╡ fec8369a-5bf4-51f0-ab11-8220b2943344
begin
    δ_quarter, δ_half = Float64[], Float64[]
    for (loops, δ) in ((3, δ_quarter), (6, δ_half))
        path = PathModel()
        straight!(path; length = lead_m)
        bend!(path; radius = loop_radius_m, angle = 2π * loops)
        straight!(path; length = lead_m)
        labframe!(path; point = (2lead_m, 0.0, 0.0))
        model = FiberModel(path; cross_section = circular_core, T_ref_K = T_paddles_K)
        fiber = solve(model)
        problem = PropagationProblem(fiber, λ_m; quantities = (:J,))
        solution = solve(problem; budgets)
        push!(δ, phase_differential(solution.J))
    end
end

# ╔═╡ 3f1c9a52-7d1e-4b8a-9c05-2e6f4a8b1d37
begin
    paddle_retardances = [δ_quarter[1], δ_quarter[1], δ_quarter[1], δ_half[1]]
    @printf("retardance at 1550 nm, %.2f K: %.4f rad (3 loops), %.4f rad (6 loops); ",
            T_paddles_K, δ_quarter[1], δ_half[1])
    @printf("Σ|Δδ| = %.3f\n", sufficient_condition_sum(paddle_retardances, plate_kinds))
end

# ╔═╡ ab9127fa-728d-5660-a8cd-58681e2896dc
md"""
The twist constant ``g``: a straight meter twisted by one radian turns the sphere about
``S_3`` by ``g``.
"""

# ╔═╡ 47d0f39b-a0b3-5f76-b57f-2f6bd64146b0
twist_constant = let
    path = PathModel()
    straight!(path; length = 1.0, twist = 1.0)
    labframe!(path; point = (1.0, 0.0, 0.0))
    model = FiberModel(path; cross_section = circular_core, T_ref_K = T_paddles_K)
    fiber = solve(model)
    problem = PropagationProblem(fiber, λ_m; quantities = (:J,))
    solution = solve(problem)
    M = mueller(solution.J)[2:4, 2:4]
    atan(M[2, 1], M[1, 1])
end

# ╔═╡ c2e3f24b-d405-595f-8bd0-5f02baefae52
md"""
## Checks of the premise

Each check sets the paddles to random angles ``θ \sim U(0, π)``, 10 sets drawn as one
ensemble and solved together, and compares each sample, `scalarize(solution, i)`, with
the model at its own angles. Untwisted, with a circular core, the stack is the
controller's wave-plate model.
"""

# ╔═╡ 57762782-6610-55c5-962f-29c67dabe0e7
let
    group = ParticleGroup()
    for k in 1:4
        newparticle!(group, "paddle_angle_$k", Uniform(0, π))
    end
    Random.seed!(5)
    draw, θ₁, θ₂, θ₃, θ₄ = solve(group; nsamples = 10)
    # The controller's angle θ sets the paddle to a = θ − π/2.
    a₁, a₂, a₃, a₄ = θ₁ - π / 2, θ₂ - π / 2, θ₃ - π / 2, θ₄ - π / 2
    path = PathModel()
    straight!(path; length = lead_m)
    bend!(path; radius = loop_radius_m, angle = 2π * 3, axis_angle = a₁ - 0)          # Q₊
    straight!(path; length = gap_m)
    bend!(path; radius = loop_radius_m, angle = 2π * 3, axis_angle = a₂ - a₁)         # Q₁
    straight!(path; length = gap_m)
    bend!(path; radius = loop_radius_m, angle = 2π * 3, axis_angle = a₃ - a₂)         # Q₂
    straight!(path; length = gap_m)
    bend!(path; radius = loop_radius_m, angle = 2π * 6, axis_angle = a₄ - a₃)         # H
    straight!(path; length = lead_m)
    model = FiberModel(path; cross_section = circular_core, T_ref_K = T_paddles_K)
    fiber = solve(model; uncertainty = draw)
    problem = PropagationProblem(fiber, λ_m; quantities = (:J,))
    solution = solve(problem; budgets, require_labframe = false)
    errors = Float64[]
    for i in 1:draw.nsamples
        θᵢ = [θ₁.particles[i], θ₂.particles[i], θ₃.particles[i], θ₄.particles[i]]
        M = mueller(scalarize(solution, i).J)[2:4, 2:4]
        push!(errors, norm(M - qqh_matrix(θᵢ, paddle_retardances)))
    end
    @printf("untwisted circular-core stack vs wave-plate model: max error %.1e\n",
            maximum(errors))
end

# ╔═╡ d287a22a-e842-5d40-a86a-a3515734dc9f
@printf("twist constant g = %.5f rad of sphere rotation per rad of twist\n",
        twist_constant)

# ╔═╡ 4252bc29-90c6-5f98-b8af-ef828bed8814
md"""
Twisted, with a circular core, the stack is the wave-plate model with a rotation about
``S_3`` by ``g`` times the twist of each span, in propagation order.
"""

# ╔═╡ 338cd7e6-05f3-5f0a-8c9d-29f5720545f3
let
    group = ParticleGroup()
    for k in 1:4
        newparticle!(group, "paddle_angle_$k", Uniform(0, π))
    end
    Random.seed!(6)
    draw, θ₁, θ₂, θ₃, θ₄ = solve(group; nsamples = 10)
    # The controller's angle θ sets the paddle to a = θ − π/2.
    a₁, a₂, a₃, a₄ = θ₁ - π / 2, θ₂ - π / 2, θ₃ - π / 2, θ₄ - π / 2
    path = PathModel()
    straight!(path; length = lead_m, twist = (a₁ - 0) / lead_m)
    bend!(path; radius = loop_radius_m, angle = 2π * 3, axis_angle = a₁ - 0)          # Q₊
    straight!(path; length = gap_m, twist = (a₂ - a₁) / gap_m)
    bend!(path; radius = loop_radius_m, angle = 2π * 3, axis_angle = a₂ - a₁)         # Q₁
    straight!(path; length = gap_m, twist = (a₃ - a₂) / gap_m)
    bend!(path; radius = loop_radius_m, angle = 2π * 3, axis_angle = a₃ - a₂)         # Q₂
    straight!(path; length = gap_m, twist = (a₄ - a₃) / gap_m)
    bend!(path; radius = loop_radius_m, angle = 2π * 6, axis_angle = a₄ - a₃)         # H
    straight!(path; length = lead_m, twist = (0 - a₄) / lead_m)
    model = FiberModel(path; cross_section = circular_core, T_ref_K = T_paddles_K)
    fiber = solve(model; uncertainty = draw)
    problem = PropagationProblem(fiber, λ_m; quantities = (:J,))
    solution = solve(problem; budgets, require_labframe = false)
    g, δ = twist_constant, paddle_retardances
    errors = Float64[]
    for i in 1:draw.nsamples
        θᵢ = [θ₁.particles[i], θ₂.particles[i], θ₃.particles[i], θ₄.particles[i]]
        aᵢ = θᵢ .- π / 2
        M = mueller(scalarize(solution, i).J)[2:4, 2:4]
        # The wave plates, with a rotation about S3 by g times each span's twist.
        expected = rotation_S3(g * (0 - aᵢ[4])) * retarder_mueller(θᵢ[4], δ[4]) *
                   rotation_S3(g * (aᵢ[4] - aᵢ[3])) * retarder_mueller(θᵢ[3], δ[3]) *
                   rotation_S3(g * (aᵢ[3] - aᵢ[2])) * retarder_mueller(θᵢ[2], δ[2]) *
                   rotation_S3(g * (aᵢ[2] - aᵢ[1])) * retarder_mueller(θᵢ[1], δ[1]) *
                   rotation_S3(g * (aᵢ[1] - 0))
        push!(errors, norm(M - expected))
    end
    @printf("twisted circular-core stack vs wave plates + twist: max error %.1e\n",
            maximum(errors))
end

# ╔═╡ 1b351268-69f6-55d3-b258-87e7b873b154
md"""
## (a) Retardance against wavelength

Shi et al.'s sufficient condition: Q-Q-Q-H reaches every rotation when the retardance
errors sum to less than ``π/2``.
"""

# ╔═╡ 41e98ebf-5e08-5bce-bc1e-987038b7d933
wavelengths_m = range(1300e-9, 1700e-9; length = 41)

# ╔═╡ 35521bac-3043-55fd-8310-271f03ba6794
begin
    δ_quarter_by_λ, δ_half_by_λ = Float64[], Float64[]
    for (loops, δ_by_λ) in ((3, δ_quarter_by_λ), (6, δ_half_by_λ))
        for wavelength_m in wavelengths_m
            path = PathModel()
            straight!(path; length = lead_m)
            bend!(path; radius = loop_radius_m, angle = 2π * loops)
            straight!(path; length = lead_m)
            labframe!(path; point = (2lead_m, 0.0, 0.0))
            model = FiberModel(path; cross_section = circular_core, T_ref_K = T_paddles_K)
            fiber = solve(model)
            problem = PropagationProblem(fiber, wavelength_m; quantities = (:J,))
            solution = solve(problem; budgets)
            push!(δ_by_λ, phase_differential(solution.J))
        end
    end
end

# ╔═╡ dc723319-a9aa-5cb4-9a9e-397f07671e47
error_sum_by_λ = [sufficient_condition_sum([δq, δq, δq, δh], plate_kinds)
                  for (δq, δh) in zip(δ_quarter_by_λ, δ_half_by_λ)]

# ╔═╡ cd7a6780-4b17-556d-8d9e-433b48895b0d
@printf("(a) Σ|Δδ| over 1300–1700 nm: %.3f to %.3f (bound π/2 = %.3f)\n",
        minimum(error_sum_by_λ), maximum(error_sum_by_λ), π / 2)

# ╔═╡ 7cc8752f-958d-5d1f-a901-1e2e742e91f0
md"""
## (b), (c) Compensation

Each link has random rotations ``M_α`` before the compensator and ``M_β`` after it,
drawn with `Canonical.rotator_random` from the link's own random stream. The algorithm
of Shi et al. solves its wave-plate model, with the paddles' true retardances, for the
compensating rotation ``M_β^T M_α^T``. The paddles are set to those angles, and the QBER
of the compensated link is recorded.
"""

# ╔═╡ eed5f960-0fda-5982-86a3-f0a094d9dcd8
link_count = 300

# ╔═╡ 62be31a3-d796-5ae0-b5d6-396b68549c1e
begin
    # The angles are not unique. For many links several sets of angles realize the target
    # exactly in the wave-plate model; solve_qqqh keeps the candidate with the smallest
    # residual, so rounding at the 1e-15 level picks among them. On the twisted paddles the
    # exact candidates give different QBERs, so panels (b) to (d) report the QBER of the
    # candidate this computation returns. At the pinned commit, moving the half-wave
    # retardance given to the solver by one bit changes the angles of 137 of the 300 links,
    # moves the median of (b) from 3.49 % to 3.67 % (and the links at or below 1 % from 23
    # to 21), and moves the medians of (c) and (d) by up to 0.5 points. The computation is
    # deterministic: the same Bifrost.jl commit, Julia version, package versions and
    # processor reproduce the figure bit for bit. A change in any of them can round
    # differently, pick other candidates, and print slightly different medians.
    links = []
    for i in 1:link_count
        rng = Xoshiro(10_000 + i)                   # the link's own random stream
        Mα = mueller(Canonical.rotator_random(rng))[2:4, 2:4]
        Mβ = mueller(Canonical.rotator_random(rng))[2:4, 2:4]
        controller = solve_qqqh(Mβ' * Mα', paddle_retardances...)
        # The controller's angle θ sets the paddle to a = θ − π/2.
        orientations = collect(controller.θ) .- π / 2
        push!(links, (; Mα, Mβ, orientations, residual = controller.residual))
    end
end

# ╔═╡ 09193f91-9308-5a10-b96c-82a08042b1d8
@printf("solver residual ‖M_model − target‖: max %.1e over %d links\n",
        maximum(link.residual for link in links), link_count)

# ╔═╡ a241732a-eae1-5362-a90e-1ceb06420b63
md"""
A control: untwisted circular-core paddles are the wave-plate model, and compensate
exactly.
"""

# ╔═╡ fc191f02-c772-5c0e-990f-d8fabb54d2f2
begin
    qber_untwisted = Float64[]
    for link in links
        a₁, a₂, a₃, a₄ = link.orientations
        path = PathModel()
        straight!(path; length = lead_m)
        bend!(path; radius = loop_radius_m, angle = 2π * 3, axis_angle = a₁ - 0)      # Q₊
        straight!(path; length = gap_m)
        bend!(path; radius = loop_radius_m, angle = 2π * 3, axis_angle = a₂ - a₁)     # Q₁
        straight!(path; length = gap_m)
        bend!(path; radius = loop_radius_m, angle = 2π * 3, axis_angle = a₃ - a₂)     # Q₂
        straight!(path; length = gap_m)
        bend!(path; radius = loop_radius_m, angle = 2π * 6, axis_angle = a₄ - a₃)     # H
        straight!(path; length = lead_m)
        model = FiberModel(path; cross_section = circular_core, T_ref_K = T_paddles_K)
        fiber = solve(model)
        problem = PropagationProblem(fiber, λ_m; quantities = (:J,))
        solution = solve(problem; budgets, require_labframe = false)
        M = mueller(solution.J)[2:4, 2:4]
        push!(qber_untwisted, 100 * link_qber(link.Mβ * M * link.Mα))
    end
end

# ╔═╡ a6f5add0-7cb3-53b2-aea3-b82fc378fe79
@printf("control, untwisted circular-core paddles: max QBER %.1e %%\n",
        maximum(qber_untwisted))

# ╔═╡ be4fae8b-6b35-5a2e-a951-b622e7f2871f
begin
    qber_circular_core = Float64[]
    for link in links
        a₁, a₂, a₃, a₄ = link.orientations
        path = PathModel()
        straight!(path; length = lead_m, twist = (a₁ - 0) / lead_m)
        bend!(path; radius = loop_radius_m, angle = 2π * 3, axis_angle = a₁ - 0)      # Q₊
        straight!(path; length = gap_m, twist = (a₂ - a₁) / gap_m)
        bend!(path; radius = loop_radius_m, angle = 2π * 3, axis_angle = a₂ - a₁)     # Q₁
        straight!(path; length = gap_m, twist = (a₃ - a₂) / gap_m)
        bend!(path; radius = loop_radius_m, angle = 2π * 3, axis_angle = a₃ - a₂)     # Q₂
        straight!(path; length = gap_m, twist = (a₄ - a₃) / gap_m)
        bend!(path; radius = loop_radius_m, angle = 2π * 6, axis_angle = a₄ - a₃)     # H
        straight!(path; length = lead_m, twist = (0 - a₄) / lead_m)
        model = FiberModel(path; cross_section = circular_core, T_ref_K = T_paddles_K)
        fiber = solve(model)
        problem = PropagationProblem(fiber, λ_m; quantities = (:J,))
        solution = solve(problem; budgets, require_labframe = false)
        M = mueller(solution.J)[2:4, 2:4]
        push!(qber_circular_core, 100 * link_qber(link.Mβ * M * link.Mα))
    end
end

# ╔═╡ b222c8da-4fcd-5c02-8c22-dbf3b95d838e
let
    q = qber_circular_core
    @printf("(b) circular core: median %.2f %%, 20th–80th %.2f–%.2f %%, ", median(q),
            quantile(q, 0.2), quantile(q, 0.8))
    @printf("at or below 1 %%: %d / %d\n", count(<=(1), q), length(q))
end

# ╔═╡ 7fb157e0-637e-57a2-90a3-546eccdfe0ba
md"""
Panel (c): paddle fiber with an elliptical core, its axis ratio setting beat lengths from
about 4 to 400 m. The beat length of each comes from the retardance of a straight meter.
"""

# ╔═╡ 69e25279-6e67-5338-8e37-d8cbf170bac1
core_axis_ratios = [1.01, 1.007, 1.005, 1.003, 1.002, 1.001, 1.0005, 1.0002, 1.0001]

# ╔═╡ afe9d6aa-48bc-5932-abf1-f8bd4c6878ed
begin
    qber_by_axis_ratio = []
    for ε in core_axis_ratios
        cross_section = SMF28(; ellipticity_axis_ratio = ε)
        qber_percent = Float64[]
        for link in links
            a₁, a₂, a₃, a₄ = link.orientations
            path = PathModel()
            straight!(path; length = lead_m, twist = (a₁ - 0) / lead_m)
            bend!(path; radius = loop_radius_m, angle = 2π * 3, axis_angle = a₁ - 0)  # Q₊
            straight!(path; length = gap_m, twist = (a₂ - a₁) / gap_m)
            bend!(path; radius = loop_radius_m, angle = 2π * 3, axis_angle = a₂ - a₁) # Q₁
            straight!(path; length = gap_m, twist = (a₃ - a₂) / gap_m)
            bend!(path; radius = loop_radius_m, angle = 2π * 3, axis_angle = a₃ - a₂) # Q₂
            straight!(path; length = gap_m, twist = (a₄ - a₃) / gap_m)
            bend!(path; radius = loop_radius_m, angle = 2π * 6, axis_angle = a₄ - a₃) # H
            straight!(path; length = lead_m, twist = (0 - a₄) / lead_m)
            model = FiberModel(path; cross_section, T_ref_K = T_paddles_K)
            fiber = solve(model)
            problem = PropagationProblem(fiber, λ_m; quantities = (:J,))
            solution = solve(problem; budgets, require_labframe = false)
            M = mueller(solution.J)[2:4, 2:4]
            push!(qber_percent, 100 * link_qber(link.Mβ * M * link.Mα))
        end
        push!(qber_by_axis_ratio, qber_percent)
    end
end

# ╔═╡ 880fec9c-8842-58a2-8027-479f1506ff50
begin
    beat_lengths_m = Float64[]
    for ε in core_axis_ratios
        path = PathModel()
        straight!(path; length = 1.0)
        labframe!(path; point = (1.0, 0.0, 0.0))
        cross_section = SMF28(; ellipticity_axis_ratio = ε)
        model = FiberModel(path; cross_section, T_ref_K = T_paddles_K)
        fiber = solve(model)
        problem = PropagationProblem(fiber, λ_m; quantities = (:J,))
        solution = solve(problem)
        push!(beat_lengths_m, 2π / phase_differential(solution.J))
    end
end

# ╔═╡ 0397f49a-90f7-5fe6-ab85-7cddb947ef9b
for (ε, L_B, q) in zip(core_axis_ratios, beat_lengths_m, qber_by_axis_ratio)
    @printf("(c) ε = %.4f, L_B = %6.1f m: median %.2f %%, 20th–80th %.2f–%.2f %%, ", ε, L_B,
            median(q), quantile(q, 0.2), quantile(q, 0.8))
    @printf("at or below 1 %%: %d / %d\n", count(<=(1), q), length(q))
end

# ╔═╡ 002c789e-6a9d-57bf-b1ac-c94f94ad7b3d
md"""
## (d) An uncertain temperature

The same compensated links, with the paddles' true temperature
``T_\mathrm{paddles} + ΔT``, where ``ΔT \sim \mathcal N(0, σ_T)`` is drawn as one
ensemble of samples shared by every link. Every sample must lie in the model's operating
window.
"""

# ╔═╡ c64977b4-7a55-52cc-8cdf-e72964851bb5
begin
    σ_T_K = 2.0
    T_sample_count = 100
    T_window_K = (200.0, 300.0)
end

# ╔═╡ d8982758-9c20-5dc3-a2b4-74650f50500c
draw, compensator_ΔT_K = let
    group = ParticleGroup()
    newparticle!(group, "compensator_dT_K", Normal(0, σ_T_K))
    Random.seed!(2027)
    solve(group; nsamples = T_sample_count)
end

# ╔═╡ 194574d5-2223-5f09-82fc-ba72e9d98151
let
    T_samples_K = T_paddles_K .+ compensator_ΔT_K.particles
    if !all(T_window_K[1] .<= T_samples_K .<= T_window_K[2])
        error("compensator temperature samples span $(extrema(T_samples_K)) K, outside " *
              "the operating window $(T_window_K) K")
    end
    @printf("(d) compensator T: %d samples, std %.2f K, %.1f to %.1f K\n",
            T_sample_count, std(T_samples_K), extrema(T_samples_K)...)
end

# ╔═╡ eb0c89e0-c9c6-5b73-9fb4-5dd55cee916f
md"""
A check: `scalarize(solution, i)`, sample ``i`` of the particle-valued solve, is the
scalar solve at that sample's temperature.
"""

# ╔═╡ 7e81db56-44af-5101-9656-d2b90bf22aaf
let
    link = links[1]
    a₁, a₂, a₃, a₄ = link.orientations
    cross_section = SMF28(; ellipticity_axis_ratio = 1.01)
    # The stack over every temperature sample, then at each of the first three alone.
    solutions = []
    for (ΔT_K, uncertainty) in ((compensator_ΔT_K, draw),
                                (compensator_ΔT_K.particles[1], nothing),
                                (compensator_ΔT_K.particles[2], nothing),
                                (compensator_ΔT_K.particles[3], nothing))
        heat = [MetaAdd(:T_K, ΔT_K)]
        path = PathModel()
        straight!(path; length = lead_m, twist = (a₁ - 0) / lead_m, meta = heat)
        bend!(path; radius = loop_radius_m, angle = 2π * 3, axis_angle = a₁ - 0,
              meta = heat)                                                            # Q₊
        straight!(path; length = gap_m, twist = (a₂ - a₁) / gap_m, meta = heat)
        bend!(path; radius = loop_radius_m, angle = 2π * 3, axis_angle = a₂ - a₁,
              meta = heat)                                                            # Q₁
        straight!(path; length = gap_m, twist = (a₃ - a₂) / gap_m, meta = heat)
        bend!(path; radius = loop_radius_m, angle = 2π * 3, axis_angle = a₃ - a₂,
              meta = heat)                                                            # Q₂
        straight!(path; length = gap_m, twist = (a₄ - a₃) / gap_m, meta = heat)
        bend!(path; radius = loop_radius_m, angle = 2π * 6, axis_angle = a₄ - a₃,
              meta = heat)                                                            # H
        straight!(path; length = lead_m, twist = (0 - a₄) / lead_m, meta = heat)
        model = FiberModel(path; cross_section, T_ref_K = T_paddles_K)
        fiber = solve(model; uncertainty)
        problem = PropagationProblem(fiber, λ_m; quantities = (:J,))
        solution = solve(problem; budgets, require_labframe = false)
        push!(solutions, solution)
    end
    errors = Float64[]
    for i in 1:3
        push!(errors, maximum(abs.(scalarize(solutions[1], i).J .- solutions[1+i].J)))
    end
    @printf("(d) particle sample vs scalar solve at the same ΔT: max |ΔJ| %.1e\n",
            maximum(errors))
end

# ╔═╡ ddc7de82-2462-525f-981f-1a4227692b8f
md"""
Per link, the QBER (%) of the compensated link over the temperature samples, from one
solve of the temperature ensemble. The QBER stays particle-valued through `mueller` and
the link's rotations; its `particles` are the samples. The shift is measured from the
link's QBER of panel (c).
"""

# ╔═╡ af45ea98-7518-5ddd-a9f0-3b265544e438
begin
    qber_by_axis_ratio_T = []
    for ε in core_axis_ratios
        cross_section = SMF28(; ellipticity_axis_ratio = ε)
        # Every link's QBER samples, link after link.
        qber_samples = Float64[]
        for link in links
            a₁, a₂, a₃, a₄ = link.orientations
            heat = [MetaAdd(:T_K, compensator_ΔT_K)]
            path = PathModel()
            straight!(path; length = lead_m, twist = (a₁ - 0) / lead_m, meta = heat)
            bend!(path; radius = loop_radius_m, angle = 2π * 3, axis_angle = a₁ - 0,
                  meta = heat)                                                        # Q₊
            straight!(path; length = gap_m, twist = (a₂ - a₁) / gap_m, meta = heat)
            bend!(path; radius = loop_radius_m, angle = 2π * 3, axis_angle = a₂ - a₁,
                  meta = heat)                                                        # Q₁
            straight!(path; length = gap_m, twist = (a₃ - a₂) / gap_m, meta = heat)
            bend!(path; radius = loop_radius_m, angle = 2π * 3, axis_angle = a₃ - a₂,
                  meta = heat)                                                        # Q₂
            straight!(path; length = gap_m, twist = (a₄ - a₃) / gap_m, meta = heat)
            bend!(path; radius = loop_radius_m, angle = 2π * 6, axis_angle = a₄ - a₃,
                  meta = heat)                                                        # H
            straight!(path; length = lead_m, twist = (0 - a₄) / lead_m, meta = heat)
            model = FiberModel(path; cross_section, T_ref_K = T_paddles_K)
            fiber = solve(model; uncertainty = draw)
            problem = PropagationProblem(fiber, λ_m; quantities = (:J,))
            solution = solve(problem; budgets, require_labframe = false)
            qber = 100 * link_qber(link.Mβ * mueller(solution.J)[2:4, 2:4] * link.Mα)
            append!(qber_samples, qber.particles)
        end
        push!(qber_by_axis_ratio_T, qber_samples)
    end
end

# ╔═╡ bad1fa83-5909-5478-8347-a7970c37a14e
# The change in each link's QBER, in percentage points, from the uncertain temperature.
qber_shift_by_axis_ratio = [abs.(q .- repeat(q0; inner = T_sample_count))
                            for (q0, q) in zip(qber_by_axis_ratio, qber_by_axis_ratio_T)]

# ╔═╡ 24922a02-35b2-59da-9703-4b3d610f2bdf
for (ε, L_B, q, shift) in zip(core_axis_ratios, beat_lengths_m, qber_by_axis_ratio_T,
                              qber_shift_by_axis_ratio)
    @printf("(d) ε = %.4f, L_B = %6.1f m, with σ_T = %.0f K: ", ε, L_B, σ_T_K)
    @printf("median %.2f %%, 20th–80th %.2f–%.2f %%, at or below 1 %%: %d / %d\n",
            median(q), quantile(q, 0.2), quantile(q, 0.8), count(<=(1), q), length(q))
    @printf("      |QBER shift|: median %.4f, 95th %.4f, max %.4f percentage points\n",
            median(shift), quantile(shift, 0.95), maximum(shift))
end

# ╔═╡ 02d3c543-42a8-53e8-b0e7-264d1b50d400
md"""
## Figure
"""

# ╔═╡ 6b072525-ba57-53bb-ac57-e62ad8d6f582
blue, orange, green = palette(:default)[1:3]

# ╔═╡ 12d1229f-4643-5cb9-a2c3-9790f89121e1
panel_a = let
    figure_defaults!()
    panel = plot(; xlabel = "wavelength (nm)", ylabel = "retardance error (rad)",
                 title = panel_label("a"), legend = :top, legendfontsize = 7,
                 xlims = (1300, 1700), ylims = (-0.65, 3.4))
    hline!(panel, [0.0]; color = :gray, linewidth = 0.6, label = "")
    hline!(panel, [π / 2]; color = :black, linestyle = :dash, linewidth = 1,
           label = "bound \$\\pi/2\$")
    plot!(panel, wavelengths_m .* 1e9, δ_quarter_by_λ .- π / 2; color = blue,
          label = "QWP paddle, 3 loops")
    plot!(panel, wavelengths_m .* 1e9, δ_half_by_λ .- π; color = orange,
          label = "HWP paddle, 6 loops")
    plot!(panel, wavelengths_m .* 1e9, error_sum_by_λ; color = :black,
          label = "\$\\Sigma|\\Delta\\delta|\$")
    panel
end

# ╔═╡ b35cd6a2-c552-5cf5-8870-790b0437b111
# Panel (b): the empirical cumulative distribution of the QBER over the links.
panel_b = let
    figure_defaults!()
    panel = plot(; xscale = :log10, xlabel = "QBER (%)", ylabel = "fraction of links",
                 title = panel_label("b"), legend = false, ylims = (0, 1.05),
                 yticks = 0:0.25:1, xlims = (0.1, 30),
                 xticks = ([0.1, 0.3, 1, 3, 10, 30], ["0.1", "0.3", "1", "3", "10", "30"]))
    vline!(panel, [median(qber_circular_core)]; color = :gray, linestyle = :dot,
           linewidth = 0.8)
    plot!(panel, sort(qber_circular_core), (1:link_count) ./ link_count;
          seriestype = :steppost, color = green)
    panel
end

# ╔═╡ 09019c3f-af17-5c45-bf03-56c314458266
# Panel (c): the median QBER against beat length, shaded from the 20th to the 80th
# percentile.
panel_c = let
    figure_defaults!()
    median_qber = median.(qber_by_axis_ratio)
    qber_20th = [quantile(q, 0.2) for q in qber_by_axis_ratio]
    qber_80th = [quantile(q, 0.8) for q in qber_by_axis_ratio]
    y_top = 10ceil(maximum(qber_80th) / 10)
    panel = plot(; xscale = :log10, xlabel = "paddle-fiber beat length (m)",
                 ylabel = "median QBER (%)", title = panel_label("c"), legend = false,
                 xlims = (4, 700),
                 xticks = ([5, 10, 30, 100, 300], ["5", "10", "30", "100", "300"]),
                 ylims = (0, y_top + 1), yticks = 0:10:y_top)
    hline!(panel, [median(qber_circular_core)]; color = blue, linestyle = :dash,
           linewidth = 1)
    plot!(panel, beat_lengths_m, median_qber;
          ribbon = (median_qber .- qber_20th, qber_80th .- median_qber), fillalpha = 0.2,
          color = green, marker = :circle, markersize = 3.5, markerstrokecolor = green)
    panel
end

# ╔═╡ c92645fe-210c-52f1-b051-ec1de0dde956
# Panel (d): the change in each link's QBER when the compensator, calibrated at
# T_paddles_K, sits at an uncertain temperature, against the beat length.
panel_d = let
    figure_defaults!()
    shift_median = median.(qber_shift_by_axis_ratio)
    shift_95th = [quantile(q, 0.95) for q in qber_shift_by_axis_ratio]
    shift_max = maximum.(qber_shift_by_axis_ratio)
    # Whole decades from below the smallest median to above the largest maximum.
    shift_decades = floor(Int, log10(minimum(shift_median))):ceil(Int,
                                                                 log10(maximum(shift_max)))
    panel = plot(; xscale = :log10, yscale = :log10,
                 xlabel = "paddle-fiber beat length (m)",
                 ylabel = "QBER change (percentage points)", title = panel_label("d"),
                 legend = :topright, xlims = (4, 700),
                 xticks = ([5, 10, 30, 100, 300], ["5", "10", "30", "100", "300"]),
                 ylims = (0.3 * 10.0^first(shift_decades), 3 * 10.0^last(shift_decades)),
                 yticks = (10.0 .^ shift_decades,
                           [@sprintf("%g", 10.0^k) for k in shift_decades]))
    plot!(panel, beat_lengths_m, shift_max; color = orange, linestyle = :dot,
          linewidth = 1, label = "maximum")
    plot!(panel, beat_lengths_m, shift_95th; color = orange,
          linestyle = :dash, linewidth = 1, label = "95th percentile")
    plot!(panel, beat_lengths_m, shift_median; color = orange,
          marker = :circle, markersize = 3.5, markerstrokecolor = orange,
          label = "median")
    annotate!(panel, 5.5, 0.55 * 10.0^first(shift_decades),
              text(@sprintf("\$T = %.0f\\,\\mathrm{K},\\ \\sigma_T = %.0f\\,\\mathrm{K}\$",
                            T_paddles_K, σ_T_K), 7, :left))
    panel
end

# ╔═╡ 62a151cc-eaa2-5843-a0f8-0557b4e02920
fig = plot(panel_a, panel_b, panel_c, panel_d; layout = (2, 2), size = (780, 520),
           margin = 3Plots.mm)

# ╔═╡ 3425a704-ae78-51ba-a38f-667f4c8dc26b
begin
    mkpath(figure_dir)
    savefig(fig, joinpath(figure_dir, "paddles.pdf"))
    println("wrote ", joinpath(figure_dir, "paddles.pdf"))
end

# ╔═╡ Cell order:
# ╟─f05f53db-fba3-5913-8073-ec5b7d6fc255
# ╠═3e879abd-0b16-532e-ab3b-acb5849d0d44
# ╟─c95b4d4f-c5f5-5381-bc89-dc12621d6688
# ╠═adde12fb-e127-59dc-aae5-f23bf2e4b748
# ╟─eb2b6a08-1f41-578f-b958-c8fb3345e228
# ╟─9323221f-b6ec-55f4-a35b-038d340fe4f2
# ╟─14be9a9d-0a81-5501-be7c-4e93987f8c03
# ╠═fec8369a-5bf4-51f0-ab11-8220b2943344
# ╠═3f1c9a52-7d1e-4b8a-9c05-2e6f4a8b1d37
# ╟─ab9127fa-728d-5660-a8cd-58681e2896dc
# ╠═47d0f39b-a0b3-5f76-b57f-2f6bd64146b0
# ╟─c2e3f24b-d405-595f-8bd0-5f02baefae52
# ╠═57762782-6610-55c5-962f-29c67dabe0e7
# ╠═d287a22a-e842-5d40-a86a-a3515734dc9f
# ╟─4252bc29-90c6-5f98-b8af-ef828bed8814
# ╠═338cd7e6-05f3-5f0a-8c9d-29f5720545f3
# ╟─1b351268-69f6-55d3-b258-87e7b873b154
# ╠═41e98ebf-5e08-5bce-bc1e-987038b7d933
# ╠═35521bac-3043-55fd-8310-271f03ba6794
# ╠═dc723319-a9aa-5cb4-9a9e-397f07671e47
# ╠═cd7a6780-4b17-556d-8d9e-433b48895b0d
# ╟─7cc8752f-958d-5d1f-a901-1e2e742e91f0
# ╠═eed5f960-0fda-5982-86a3-f0a094d9dcd8
# ╠═62be31a3-d796-5ae0-b5d6-396b68549c1e
# ╠═09193f91-9308-5a10-b96c-82a08042b1d8
# ╟─a241732a-eae1-5362-a90e-1ceb06420b63
# ╠═fc191f02-c772-5c0e-990f-d8fabb54d2f2
# ╠═a6f5add0-7cb3-53b2-aea3-b82fc378fe79
# ╠═be4fae8b-6b35-5a2e-a951-b622e7f2871f
# ╠═b222c8da-4fcd-5c02-8c22-dbf3b95d838e
# ╟─7fb157e0-637e-57a2-90a3-546eccdfe0ba
# ╠═69e25279-6e67-5338-8e37-d8cbf170bac1
# ╠═afe9d6aa-48bc-5932-abf1-f8bd4c6878ed
# ╠═880fec9c-8842-58a2-8027-479f1506ff50
# ╠═0397f49a-90f7-5fe6-ab85-7cddb947ef9b
# ╟─002c789e-6a9d-57bf-b1ac-c94f94ad7b3d
# ╠═c64977b4-7a55-52cc-8cdf-e72964851bb5
# ╠═d8982758-9c20-5dc3-a2b4-74650f50500c
# ╠═194574d5-2223-5f09-82fc-ba72e9d98151
# ╟─eb0c89e0-c9c6-5b73-9fb4-5dd55cee916f
# ╠═7e81db56-44af-5101-9656-d2b90bf22aaf
# ╟─ddc7de82-2462-525f-981f-1a4227692b8f
# ╠═af45ea98-7518-5ddd-a9f0-3b265544e438
# ╠═bad1fa83-5909-5478-8347-a7970c37a14e
# ╠═24922a02-35b2-59da-9703-4b3d610f2bdf
# ╟─02d3c543-42a8-53e8-b0e7-264d1b50d400
# ╟─6b072525-ba57-53bb-ac57-e62ad8d6f582
# ╟─12d1229f-4643-5cb9-a2c3-9790f89121e1
# ╟─b35cd6a2-c552-5cf5-8870-790b0437b111
# ╟─09019c3f-af17-5c45-bf03-56c314458266
# ╟─c92645fe-210c-52f1-b051-ec1de0dde956
# ╟─62a151cc-eaa2-5843-a0f8-0557b4e02920
# ╠═3425a704-ae78-51ba-a38f-667f4c8dc26b
# ╟─6c299848-3994-509a-8fef-f81555932d75
