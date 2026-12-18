### A Pluto.jl notebook ###
# v1.1.0

using Markdown
using InteractiveUtils

# ╔═╡ 8a9c7962-169c-50b1-8708-d978e79aafb8
begin
    import Pkg
    Pkg.activate(@__DIR__)
    Pkg.instantiate()
    using Bifrost
    using Bifrost.PolarizationMath.Canonical: D
    using Bifrost.Plots: collect_adaptive_steps
    using LinearAlgebra, Statistics, Distributions
    import Random, Plots
    # The Plots.jl Plotly backend loads its integration through Main.
    @eval Main import Plots
    import PlutoUI, PlotlyBase
    using MonteCarloMeasurements: Particles, StaticParticles
    include(joinpath(@__DIR__, "test_helper.jl"))
    using .DemoHelper
    Plots.gr()
    DEMO_XS = SMF28()
    DEMO_T_K = 297.15
    PATH_XS = DEMO_XS
    PATH_λ_M = 1550e-9
    PATH_INPUT = D()
    nothing
end

# ╔═╡ d1074092-7ae7-5602-849b-4b0a1bea4ad0
Markdown.parse(raw"""
# Polarization in optical fibers

Explore fiber geometry, polarization transport, and uncertainty in fifteen examples. Drag the 3D scenes to rotate them. In the path inspectors, scrub the arc-length slider to follow the transverse frame and the polarization state.
""")

# ╔═╡ 499f6ca3-1905-4b35-913c-84ca483946ec
PlutoUI.TableOfContents(depth=2)

# ╔═╡ 3299ffba-cd76-54de-8bb9-197fb001d80b
begin
    function sample_input(name, distribution, n)
        group = ParticleGroup()
        newparticle!(group, name, distribution)
        Random.seed!(Bifrost.TEST_SEED)
        return solve(group; nsamples=n)
    end
end

# ╔═╡ 27b247d3-d942-5d3a-b85c-73c129ebe740
Markdown.parse(raw"""
## 1 · Propagation through a quarter bend

Two 0.5 m leads flank a 50 mm quarter bend. For a Jones matrix the fiber includes a connector to the lab port. For the delay of the bend alone, leave the end open.
""")

# ╔═╡ f3a14345-6bcf-56c1-8a8f-202137a5c905
begin
    function quarter_bend(radius; port)
        p = PathModel()
        straight!(p; length=0.5)
        bend!(p; radius, angle=π/2)
        straight!(p; length=0.5)
        port && labframe!(p; point=(2,0,0))
        FiberModel(p; cross_section=DEMO_XS, T_ref_K=DEMO_T_K)
    end
end

# ╔═╡ dc9f71da-1266-5d77-a94a-65c7d10fc5f5
quarter_solution = solve(PropagationProblem(quarter_bend(0.05; port=true), PATH_λ_M; quantities=(:J, :J_dw, :dgd)))

# ╔═╡ eeba4f93-c85f-502a-9800-1cb6ff2973f3
quarter_solution.J

# ╔═╡ 0ecade9d-a468-5dc5-978d-fb63a24e209f
Markdown.parse(raw"""
### 1.1 · Radius uncertainty

Each of the 50 sampled radii gives one lab-frame Jones matrix.
""")

# ╔═╡ 5e4c3e3e-b242-53b7-8377-a5dfc0d2dc2d
let
    draw, radius = sample_input("radius_m", Normal(0.05, 0.002), 50)
    problem = PropagationProblem(quarter_bend(radius; port=true), PATH_λ_M; quantities=(:J,))
    solve(problem; uncertainty=draw).J[1,1]
end

# ╔═╡ 85931616-1e67-58a7-a9f6-8484fa5eee88
Markdown.parse(raw"""
### 1.2 · Differential group delay

Compare the open bend with a straight circular-core control. For the connected fiber, compare the reported delay with the eigenvalue spacing of its Hermitian PMD generator.
""")

# ╔═╡ 22d11141-20f7-5c0e-b640-95500a465efa
let
    path = PathModel()
    straight!(path; length=1.0)
    control = FiberModel(path; cross_section=DEMO_XS, T_ref_K=DEMO_T_K)
    delay(m) = 1e15 * solve(PropagationProblem(m, PATH_λ_M; quantities=(:dgd,))).dgd
    H = Bifrost.PathIntegral.pmd_generator(quarter_solution.J, quarter_solution.J_dw)
    (; bend_fs=delay(quarter_bend(0.05; port=false)), straight_fs=delay(control),
       connected_fs=1e15*quarter_solution.dgd,
       connected_from_H_fs=1e15 * (eigmax(Hermitian(H)) - eigmin(Hermitian(H))),
       pmd_generator=H)
end

# ╔═╡ 809650dd-bc4d-58ef-ad13-6144bf954f36
inline_plot(let
    fiber = solve(quarter_bend(0.05; port=false))
    wavelengths = 1500:5:1600
    delays = [1e15 * solve(PropagationProblem(fiber,nm*1e-9; quantities=(:dgd,))).dgd
              for nm in wavelengths]
    PlotlyBase.Plot(PlotlyBase.scatter(x=wavelengths,y=delays,mode="lines"),
        PlotlyBase.Layout(height=380, title="Open quarter bend",
            margin=PlotlyBase.attr(l=85,r=20,t=52,b=60),
            xaxis=PlotlyBase.attr(title="Wavelength (nm)"),
            yaxis=PlotlyBase.attr(title="DGD (fs)", tickformat=".5f", nticks=5)))
end)

# ╔═╡ d4a910b7-69ec-5526-bbbc-f34def3b1c80
Markdown.parse(raw"""
## 2 · Path geometry

Path geometry and the polarization response it produces. Authoring on a `PathBuilder`:
the constructor sets the start point and heading, segment verbs append segments in order
(`jumpto!` appends a connector to a global target), and `build` places them into a
`Path`. Each example wraps its builder in a `FiberModel` with the circular-core
`PATH_XS` (`ellipticity_axis_ratio = 1`), so every birefringence comes from the path —
bends and mechanical twist.

Figures use the **path inspector**, `inspect(Fiber(model); λ_m, input_state)`: the slider scrubs arc
length, carrying the local T̂/N̂/B̂ triad, the normal–binormal plane, a red arrow at
the accumulated spin phase, and a live readout (s; x, y, z; κ; τ_geom; τ_spin;
∫τ_spin ds). Axes are fixed to the content's bounding box. The Poincaré-sphere inset
traces the output state S(s) for a diagonal input `PATH_INPUT = D()` — H is an
eigenstate of an in-plane bend and would sit still on the planar paths — with a cursor
dot at the slider's s. Bend radii are a few centimeters or less, where bend
birefringence moves the state visibly.
""")

# ╔═╡ 916b3d71-866e-5f2c-a147-063cf19cf8fa
Markdown.parse(raw"""
### 2.1 · A simple multi-segment path

**Lesson**: the four curve primitives compose with tangent (G1) continuity at every
join, and the built path answers scalar queries — `path_length`, and `writhe`
(zero: this path is planar).
""")

# ╔═╡ 68411f34-8c36-5552-b408-ff1ebbdab1af
inline_plot(let
    pb = PathBuilder()
    straight!(pb; length = 0.020, meta = [Nickname("Straight")])
    bend!(pb;     radius = 0.010, angle = π / 2, meta = [Nickname("Bend")])
    straight!(pb; length = 0.024, meta = [Nickname("Straight")])
    catenary!(pb; a = 0.006, length = 0.020, axis_angle = 0.0, meta = [Nickname("Catenary")])
    bend!(pb;     radius = 0.012, angle = π / 3, meta = [Nickname("Bend")])
    straight!(pb; length = 0.016, meta = [Nickname("Straight")])
    model = FiberModel(pb; cross_section = PATH_XS)
    fiber = Fiber(model)

    println("Arc length: ", path_length(fiber.path), " m")
    println("Writhe:     ", writhe(fiber.path; n = 128))
    (inspect(fiber; λ_m = PATH_λ_M, input_state = PATH_INPUT,
                      title = "One path: straights, bends, catenary"))
end)

# ╔═╡ c9eb2987-eb97-5ff4-9c1f-98a4f2c9153f
Markdown.parse(raw"""
### 2.2 · Nicknames label segments

**Lesson**: a `Nickname` names a segment's part in the route, and the inspector floats
it at that segment's midpoint. The parts of one path — here a lead straight, a 90° bend
and a helix — are labeled where they are authored, segment by segment.
""")

# ╔═╡ 6342069f-f045-5e60-8914-bc384c467b9c
inline_plot(let
    R = 0.02
    pb = PathBuilder()
    straight!(pb; length = 0.08, meta = [Nickname("part 1: straight")])
    bend!(pb;     radius = R, angle = π / 2, meta = [Nickname("part 2: 90° bend")])
    helix!(pb;    radius = 0.010, pitch = 0.008, turns = 1.5, axis_angle = π / 2,
                  meta = [Nickname("part 3: helix")])           # coils toward +y
    model = FiberModel(pb; cross_section = PATH_XS)
    fiber = Fiber(model)

    println("Segments:   ", length(fiber.path.seg))
    println("Arc length: ", path_length(fiber.path), " m")
    (inspect(fiber; λ_m = PATH_λ_M, input_state = PATH_INPUT, fidelity = 2.0,
                      title = "Nicknames: three parts of one path"))
end)

# ╔═╡ 06ff2cab-03f8-506e-a90a-5a0b2abd472f
Markdown.parse(raw"""
### 2.3 · Three paddles with twist

**Lesson**: `axis_angle` rotates the helix axis about the incoming tangent, measured in
the construction frame the path arrives with — and every bend and helix carries that
frame forward. Equal orientations therefore need not share one `axis_angle` value: the
frame reaches paddles 2 and 3 rotated by π relative to paddle 1's, so
`axis_angle = π/6 + π` turns them π/6 from paddle 1. Each U-turn's first bend likewise
takes the `axis_angle` that steps it along +x from the frame the preceding helix leaves
behind. Entry stays tangent-continuous for every value; the exit direction (and the
lead-out straight) swings around.
""")

# ╔═╡ 9e1f2ece-a90c-58c4-b51f-4b09c4b2c9ac
inline_plot(let
    leadinout = 0.05

    # One paddle: a lead-in twisted by -a, a three-turn helix, a lead-out that untwists.
    function paddle!(pb, a; axis_angle)
        straight!(pb; length = leadinout, twist = -a / leadinout)
        helix!(pb;    radius = 0.018 + 0.000450, pitch = 0.0009, turns = 3.0,
                      axis_angle = axis_angle)
        straight!(pb; length = leadinout, twist = a / leadinout)
        return pb
    end

    # A U-turn down and back up, so the next paddle stands beside this one.
    function tonext!(pb; axis_angle)
        bend!(pb;     radius = 0.02, angle = π, axis_angle = axis_angle)
        straight!(pb; length = leadinout * 2)
        bend!(pb;     radius = 0.02, angle = π, axis_angle = π)
        return pb
    end

    pb = PathBuilder()
    paddle!(pb, 0.0;   axis_angle = 0.0)
    tonext!(pb;        axis_angle = π / 2)       # steps along +x
    paddle!(pb, π / 6; axis_angle = π / 6 + π)   # π/6 from paddle 1
    tonext!(pb;        axis_angle = π / 3)       # steps along +x
    paddle!(pb, π / 6; axis_angle = π / 6 + π)   # π/6 from paddle 1
    three_paddles = FiberModel(pb; cross_section = PATH_XS)

    (inspect(Fiber(three_paddles); λ_m = PATH_λ_M, input_state = PATH_INPUT, title="Three twisted paddles",
                      nsteps = 400))
end)

# ╔═╡ 8b087720-7b11-5308-a62a-ea841cda473c
Markdown.parse(raw"""
### 2.4 · The paddle: one path, four connectors, `min_bend_radius`

**Lesson**: one `PathBuilder` chains straight legs and `jumpto!` connectors under one
global arc length. Each connector lands on its global `point` with its global
`incoming_tangent` and takes its own `min_bend_radius`; every connector here is
interior — a straight leg follows it.
""")

# ╔═╡ 1bfc50c3-48c0-5396-b976-3b6f6494a1ab
inline_plot(let
    pb = PathBuilder()
    straight!(pb; length = 0.1, meta = [Nickname("leg 1")])
    jumpto!(pb; point = (0.1, 0.0, 0.1), incoming_tangent = (0.0, 0.0, -1.0),
            min_bend_radius = 0.04)
    straight!(pb; length = 0.1, meta = [Nickname("leg 2")])
    jumpto!(pb; point = (0.2, 0.0, 0.0), incoming_tangent = (0.0, 0.0, 1.0),
            min_bend_radius = 0.01)
    straight!(pb; length = 0.1, meta = [Nickname("leg 3")])
    jumpto!(pb; point = (0.3, 0.0, 0.1), incoming_tangent = (0.0, 0.0, -1.0),
            min_bend_radius = 0.005)
    straight!(pb; length = 0.1, meta = [Nickname("leg 4")])
    # Leg 4 ends at (0.3, 0, 0.1) + 0.1·(0, 0, -1) = (0.3, 0, 0), heading -z. The return
    # connector lands 0.1 m along -x, at (0.2, 0, 0), heading back up +z.
    jumpto!(pb; point = (0.2, 0.0, 0.0), incoming_tangent = (0.0, 0.0, 1.0),
            min_bend_radius = 0.01, meta = [Nickname("return")])
    straight!(pb; length = 0.1, meta = [Nickname("leg 5")])

    paddle = Fiber(FiberModel(pb; cross_section = PATH_XS))
    println("Path arc length: ", path_length(paddle.path), " m")
    (inspect(paddle; λ_m = PATH_λ_M, input_state = PATH_INPUT, fidelity = 4.0,
            title = "Paddle: five straight legs joined by four jumpto! connectors"))
end)

# ╔═╡ 72dbc078-2952-5ce1-af8e-93720ee5757a
Markdown.parse(raw"""
## 3 · Modify — meta on segment fields

**Lesson of the class**: `MetaAdd(:field, δ)` / `MetaMul(:field, f)` meta perturbs one
declared field of one segment, applied by `Fiber(builder; ...)` during its single
build. Plain `Float64` perturbations make the geometric meaning of each field
visible. With no anchor, everything downstream of the perturbed segment rides along
rigidly (see §7). In every row: perturbed segment red, fixed segments
green.
""")

# ╔═╡ 4b266f16-7a5d-5038-bbf0-39a0d85108ec
begin
    # Inverted-U baseline; `target_meta` attaches to segment `target_idx`
    # (1 = first straight, 2 = π-bend, 3 = second straight).
    function modify_variant(target_idx, target_meta)
        pb = PathBuilder()
        straight!(pb; length = 1.0, meta = target_idx == 1 ? target_meta : AbstractMeta[])
        bend!(pb; radius = 0.5, angle = π, axis_angle = 0.0,
              meta = target_idx == 2 ? target_meta : AbstractMeta[])
        straight!(pb; length = 1.0, meta = target_idx == 3 ? target_meta : AbstractMeta[])
        return Fiber(pb; cross_section = DEMO_XS, T_ref_K = DEMO_T_K).path
    end

    # Same with a helix inserted (1 = straight, 2 = bend, 3 = helix, 4 = straight).
    function modify_variant_helix(target_idx, target_meta)
        pb = PathBuilder()
        straight!(pb; length = 1.0, meta = target_idx == 1 ? target_meta : AbstractMeta[])
        bend!(pb; radius = 0.5, angle = π, axis_angle = 0.0,
              meta = target_idx == 2 ? target_meta : AbstractMeta[])
        helix!(pb; radius = 0.15, pitch = 0.25, turns = 1.5, axis_angle = 0.0,
               meta = target_idx == 3 ? target_meta : AbstractMeta[])
        straight!(pb; length = 1.0, meta = target_idx == 4 ? target_meta : AbstractMeta[])
        return Fiber(pb; cross_section = DEMO_XS, T_ref_K = DEMO_T_K).path
    end
end

# ╔═╡ 29ed5ffd-c9ed-5fbf-ab83-c004d3a6de1b
Markdown.parse(raw"""
### 3.1 · `MetaAdd` on the inverted-U — `:length`, `:radius`, `:angle`
""")

# ╔═╡ e3a19aff-15cf-5593-87d5-b2a7e4d7ec48
inline_plot(let
    (dh_variant_row([("baseline",              modify_variant(1, AbstractMeta[]), Int[]),
                              ("−0.4 m", modify_variant(1, [MetaAdd(:length, -0.4)]), [1])];
                             spacing = 2.5,
                             title = "MetaAdd(:length) on the first straight"))
end)

# ╔═╡ 2a43b0ca-bf93-5360-b736-a2b6049011f9
inline_plot(let
    (dh_variant_row([("baseline",               modify_variant(2, AbstractMeta[]), Int[]),
                              ("−0.25 m", modify_variant(2, [MetaAdd(:radius, -0.25)]), [2]),
                              ("+0.50 m", modify_variant(2, [MetaAdd(:radius,  0.50)]), [2])];
                             spacing = 2.5,
                             title = "MetaAdd(:radius) on the bend"))
end)

# ╔═╡ b0cae5d8-4657-55da-9daa-1d15d84d05f1
inline_plot(let
    (dh_variant_row([("baseline",             modify_variant(2, AbstractMeta[]), Int[]),
                              ("−π/2 rad", modify_variant(2, [MetaAdd(:angle, -π / 2)]), [2]),
                              ("+π/4 rad", modify_variant(2, [MetaAdd(:angle,  π / 4)]), [2]),
                              ("+π rad",   modify_variant(2, [MetaAdd(:angle,  π)]),     [2])];
                             spacing = 2.5,
                             title = "MetaAdd(:angle) on the bend — +π closes the circle"))
end)

# ╔═╡ d83911bd-85f9-5c86-b15f-c1ea5d3ad16b
Markdown.parse(raw"""
### 3.2 · `MetaMul` on the inverted-U

`MetaMul(:length, factor)` scales the first straight segment along its local tangent.
The two variants shorten it to half its original length and lengthen it by 50%.
""")

# ╔═╡ ecbf6ff2-7eb8-562d-b4d0-a250c3eb98dd
inline_plot(let
    (dh_variant_row([("baseline",              modify_variant(1, AbstractMeta[]), Int[]),
                              ("× 0.5", modify_variant(1, [MetaMul(:length, 0.5)]), [1]),
                              ("× 1.5", modify_variant(1, [MetaMul(:length, 1.5)]), [1])];
                             spacing = 2.5,
                             title = "MetaMul(:length) on the first straight"))
end)

# ╔═╡ 020fd9db-ec69-5bda-952d-e1305b7331de
inline_plot(let
    (dh_variant_row([("baseline",             modify_variant(2, AbstractMeta[]), Int[]),
                              ("× 0.5", modify_variant(2, [MetaMul(:radius, 0.5)]), [2]),
                              ("× 2.0", modify_variant(2, [MetaMul(:radius, 2.0)]), [2])];
                             spacing = 2.5,
                             title = "MetaMul(:radius) on the bend"))
end)

# ╔═╡ 1eaff998-7500-568d-b86f-5b0021ad5a8c
inline_plot(let
    (dh_variant_row([("baseline",             modify_variant(2, AbstractMeta[]), Int[]),
                              ("× 0.5",  modify_variant(2, [MetaMul(:angle, 0.5)]),  [2]),
                              ("× 1.25", modify_variant(2, [MetaMul(:angle, 1.25)]), [2])];
                             spacing = 2.5,
                             title = "MetaMul(:angle) on the bend"))
end)

# ╔═╡ c982646e-ad96-54ce-8027-bbba2f836df2
Markdown.parse(raw"""
### 3.3 · Meta on the helix — `:radius`, `:pitch`, `:turns`

**Lesson**: the same meta reads differently on each helix field it targets —
`:radius` fattens the coil (pitch fixed), `:pitch` stretches it axially, `:turns`
changes the winding count and hence the exit phase and direction.
""")

# ╔═╡ df2e7529-e43b-5d3e-9c16-55c3ef5741d3
inline_plot(let
    (dh_variant_row([("baseline",               modify_variant_helix(3, AbstractMeta[]), Int[]),
                              ("−0.05 m", modify_variant_helix(3, [MetaAdd(:radius, -0.05)]), [3]),
                              ("+0.10 m", modify_variant_helix(3, [MetaAdd(:radius,  0.10)]), [3])];
                             spacing = 3.5,
                             title = "MetaAdd(:radius) on the helix"))
end)

# ╔═╡ b4f1a000-6648-5a79-b35c-3545a44c4ee5
inline_plot(let
    (dh_variant_row([("baseline",              modify_variant_helix(3, AbstractMeta[]), Int[]),
                              ("−0.10 m", modify_variant_helix(3, [MetaAdd(:pitch, -0.10)]), [3]),
                              ("+0.20 m", modify_variant_helix(3, [MetaAdd(:pitch,  0.20)]), [3])];
                             spacing = 3.5,
                             title = "MetaAdd(:pitch) on the helix"))
end)

# ╔═╡ 5b9cf312-748d-5a1c-876c-fe6b5f404acc
inline_plot(let
    (dh_variant_row([("baseline",             modify_variant_helix(3, AbstractMeta[]), Int[]),
                              ("−0.5 turns", modify_variant_helix(3, [MetaAdd(:turns, -0.5)]), [3]),
                              ("+0.5 turns", modify_variant_helix(3, [MetaAdd(:turns,  0.5)]), [3])];
                             spacing = 3.5,
                             title = "MetaAdd(:turns) on the helix"))
end)

# ╔═╡ 09c8dc2f-c963-5cc2-8752-72d6ecc78451
inline_plot(let
    (dh_variant_row([("baseline",             modify_variant_helix(3, AbstractMeta[]), Int[]),
                              ("× 0.5", modify_variant_helix(3, [MetaMul(:radius, 0.5)]), [3]),
                              ("× 2.0", modify_variant_helix(3, [MetaMul(:radius, 2.0)]), [3])];
                             spacing = 3.5,
                             title = "MetaMul(:radius) on the helix"))
end)

# ╔═╡ 6254cc56-54c5-5e8b-9fab-4dfaf6c3101e
inline_plot(let
    (dh_variant_row([("baseline",            modify_variant_helix(3, AbstractMeta[]), Int[]),
                              ("× 0.5", modify_variant_helix(3, [MetaMul(:pitch, 0.5)]), [3]),
                              ("× 2.0", modify_variant_helix(3, [MetaMul(:pitch, 2.0)]), [3])];
                             spacing = 3.5,
                             title = "MetaMul(:pitch) on the helix"))
end)

# ╔═╡ 115157ad-f9fc-5742-8fe9-d6f1a4e10ff0
inline_plot(let
    (dh_variant_row([("baseline",             modify_variant_helix(3, AbstractMeta[]), Int[]),
                              ("× 0.67", modify_variant_helix(3, [MetaMul(:turns, 0.67)]), [3]),
                              ("× 1.5",  modify_variant_helix(3, [MetaMul(:turns, 1.5)]),  [3])];
                             spacing = 3.5,
                             title = "MetaMul(:turns) on the helix"))
end)

# ╔═╡ d75c6fba-3e1e-5c5e-86bd-198af75db492
Markdown.parse(raw"""
## 4 · Material spin

**Lesson of the class**: `spin!(pb; rate)` before the first segment opens one spin run
covering the whole path; the geometry layer resolves it into path-coordinate spin carried
independently of the frame geometry. Spin rotates the core's own birefringence axes, so
it moves the polarization only when the core has some. Both examples use the same
8-turn helix.
""")

# ╔═╡ 662648a5-a39f-589d-a434-5f632fb048e6
Markdown.parse(raw"""
### 4.1 · Spin on a circular core

**Lesson**: scrub the slider: τ_spin reads 6.2832 rad/m everywhere, ∫τ_spin ds grows
linearly, and the red spin arrow rotates in the normal–binormal plane while T̂/N̂/B̂
follow the helix's geometric torsion. The core is circular, so material spin has no
optical effect: the Poincaré trace is the helix's bend birefringence alone, and is the
same with the `spin!` line removed.
""")

# ╔═╡ ddaa990b-4842-591c-93b1-ca35a6305b0f
inline_plot(let
    pb = PathBuilder()
    spin!(pb; rate = 2π)
    straight!(pb; length = 0.1, meta = [Nickname("lead-in")])
    helix!(pb; radius = 0.02, pitch = 0.01, turns = 8.0, axis_angle = 0.0,
           meta = [Nickname("helix")])
    straight!(pb; length = 0.1, meta = [Nickname("lead-out")])
    fiber = Fiber(FiberModel(pb; cross_section = PATH_XS))

    (inspect(fiber; λ_m = PATH_λ_M, input_state = PATH_INPUT, nsteps = 500,
                  title = "Helix with material spin (2π rad/m)"))
end)

# ╔═╡ e6d4c6d3-6226-5d2e-964c-c901c25b82ea
Markdown.parse(raw"""
### 4.2 · Spin acts through core ellipticity

**Lesson**: the same helix with an elliptical core (`ellipticity_axis_ratio = 1.02`).
With `spin_rate = 0` or slow spin the core ellipticity adds to the bend birefringence,
and the trace departs from §4.1's circular-core trace by up to ~85°; faster spin
averages the ellipticity away — ~20° at `spin_rate = 2π`, ~4° at `10π`. Change
`spin_rate` (try 0, π, 2π, 10π) and watch the trace on the sphere.
""")

# ╔═╡ 82f988e7-114d-551d-9da0-7d578430f7b2
inline_plot(let
    spin_rate = π   # rad/m
    pb = PathBuilder()
    spin!(pb; rate = spin_rate)
    straight!(pb; length = 0.1, meta = [Nickname("lead-in")])
    helix!(pb; radius = 0.02, pitch = 0.01, turns = 8.0, axis_angle = 0.0,
           meta = [Nickname("helix")])
    straight!(pb; length = 0.1, meta = [Nickname("lead-out")])
    fiber = Fiber(FiberModel(pb; cross_section = SMF28(ellipticity_axis_ratio = 1.02)))

    (inspect(fiber; λ_m = PATH_λ_M, input_state = PATH_INPUT, nsteps = 500,
                  title = "Elliptical core (axis ratio 1.02), spin " *
                          "$(round(spin_rate; digits = 2)) rad/m"))
end)

# ╔═╡ 718a1c0a-f0aa-51af-a8bc-ba6fc4edf3b4
Markdown.parse(raw"""
## 5 · Adaptive step-doubling diagnostic

**Lesson**: the production step controller concentrates effort where the generator
varies fastest. On the smooth noncommuting generator

```math
K(s) = α\,i\,σ_x\cos(πs) + β\,i\,σ_z\sin(2πs), \qquad α = 1.2,\; β = 0.9,\; s ∈ [0, 2]
```

`collect_adaptive_steps` (a recording mirror of `_propagate_interval!`; the solver is
untouched) logs every trial. Watch for: step growth where ‖K(s)‖ dips, the short
rejection cascades (✕) right after, and err/tol hugging the threshold from below
with no accepted step above it.
""")

# ╔═╡ 7f83d379-b199-54c0-aed4-e19b67713c87
inline_plot(let
    SX = ComplexF64[0 1; 1 0]
    SZ = ComplexF64[1 0; 0 -1]
    α, β = 1.2, 0.9
    K = s -> α * im * cos(π * s) .* SX + β * im * sin(2π * s) .* SZ

    J0 = Matrix{ComplexF64}(I, 2, 2)
    J, records = collect_adaptive_steps(K, 0.0, 2.0, J0; rtol = 1e-6, atol = 1e-9)

    println("accepted: ", count(r -> r.accepted, records),
            "   rejected: ", count(r -> !r.accepted, records))

    dh_adaptive_panels(records, s -> opnorm(K(s)), 0.0, 2.0;
        rtol = 1e-6, atol = 1e-9,
        components = [("α·cos(πs)  [σx coeff]", s -> α * cos(π * s),  "#1f77b4"),
                      ("β·sin(2πs) [σz coeff]", s -> β * sin(2π * s), "#ff7f0e")],
        title = "Adaptive step-doubling on a noncommuting K(s)")
end)

# ╔═╡ 4e1c0bb3-257e-5d39-83f6-e7bfb4b078c2
Markdown.parse(raw"""
## 6 · Connectors — 2D sweeps

**Lesson of the class**: `jumpto!` appends a connector to a **global** `point`, with an
optional global `incoming_tangent` and `min_bend_radius`; the path continues from the
landing point, so segments may follow a connector. Each sweep varies one connector
degree of freedom; connector red, context green; x–z projection (all paths lie in
y = 0).
""")

# ╔═╡ bb849070-51b3-5a61-b879-b666cf960cd2
Markdown.parse(raw"""
### 6.1 · JumpTo: target point (global frame)
""")

# ╔═╡ 2232c508-ff44-5263-bcce-79ff36ed2bd0
inline_plot(let
    dh_variant_row_2d(
        [("x = $(x)", jumpto_point_path((x, 0.0, 1.5)), [2]) for x in (0.0, 0.3, 0.6, 1.0)];
        spacing = 2.5, title = "JumpTo(point = (x, 0, 1.5)): transverse sweep")
end)

# ╔═╡ c482ae05-4649-5b03-9dea-e60702f2c8a1
Markdown.parse(raw"""
### 6.2 · JumpTo: incoming tangent (global frame)
""")

# ╔═╡ 62c17193-8427-5214-a3f1-25b5bd8d8abb
begin
    function jumpto_tangent_path(incoming_tangent)
        pb = PathBuilder()
        straight!(pb; length = 1.0)
        jumpto!(pb; point = (0.5, 0.0, 1.5), incoming_tangent = incoming_tangent, min_bend_radius = 0.10)
        straight!(pb; length = 1.0)
        return build(pb)
    end
end

# ╔═╡ 0c62e14a-a2ca-5497-ab03-80e3902b217d
inline_plot(let
    dh_variant_row_2d(
        [("incoming = (+1,0,0)",    jumpto_tangent_path((1.0, 0.0, 0.0)),                  [2]),
         ("incoming = (0,0,+1)",    jumpto_tangent_path((0.0, 0.0, 1.0)),                  [2]),
         ("incoming = (-1,0,1)/√2", jumpto_tangent_path((-1 / sqrt(2), 0.0, 1 / sqrt(2))), [2])];
        spacing = 2.5, title = "JumpTo: incoming tangent sweep (global frame)")
end)

# ╔═╡ 5c561ba5-8ef6-5b27-9d04-22f3e37c8ada
Markdown.parse(raw"""
### 6.3 · JumpTo routing: a serpentine of waypoints

**Lesson**: composite routing through global waypoints with anti-parallel landing
tangents — one path, three `jumpto!` connectors with straights between them.
""")

# ╔═╡ e350643a-6ded-535f-9cf5-3006fdbef620
routing = let
    pb = PathBuilder()
    straight!(pb; length = 1.0)
    jumpto!(pb; point = (1.0, 0.0, 1.0), incoming_tangent = (0.0, 0.0, -1.0),
            min_bend_radius = 0.1)
    straight!(pb; length = 1.0)
    jumpto!(pb; point = (2.0, 0.0, 0.0), incoming_tangent = (0.0, 0.0, 1.0),
            min_bend_radius = 0.1)
    straight!(pb; length = 1.0)
    jumpto!(pb; point = (3.0, 0.0, 1.0), incoming_tangent = (0.0, 0.0, -1.0),
            min_bend_radius = 0.1)
    build(pb)
end

# ╔═╡ 60b2022a-98f7-5aa5-bf00-768f0a5a300e
inline_plot(let
    dh_variant_row_2d([("composite", routing, [2, 4, 6])];
                      spacing = 0.0, title = "JumpTo routing: serpentine through waypoints")
end)

# ╔═╡ d67a7e8a-d67a-5b6e-949c-24921c1cfbd6
Markdown.parse(raw"""
### 6.4 · JumpTo `min_bend_radius`: a feasibility sweep

The two ends of this U-turn are 1 m apart. A 0.49 m minimum bend radius fits.
0.51 m is infeasible. The crossover agrees with a semicircle of radius 0.50 m.
For infeasible radii the figure shows the lead-in alone.
""")

# ╔═╡ 89fb1efd-1005-503e-871d-ba4932f05771
inline_plot(let
    function mbr_path(mbr)
        pb = PathBuilder()
        straight!(pb; length = 1.0)
        jumpto!(pb; point = (1.0, 0.0, 1.0), incoming_tangent = (0.0, 0.0, -1.0),
                min_bend_radius = mbr)
        straight!(pb; length = 1.0)
        return build(pb)
    end

    lead_in_only() = begin
        pb = PathBuilder()
        straight!(pb; length = 1.0)
        build(pb)
    end

    variants = map((0.10, 0.30, 0.49, 0.51, 0.70)) do mbr
        path, err = dh_try_build(() -> mbr_path(mbr))
        err === nothing ? ("$(mbr) m", path, [2]) :
                          ("$(mbr) m<br>infeasible", lead_in_only(), Int[])
    end

    dh_variant_row_2d(collect(variants); spacing = 2.0,
        title = "Minimum bend radius for a 1 m U-turn")
end)

# ╔═╡ a1259cef-1416-54fd-b09b-ece1ae32c68a
Markdown.parse(raw"""
## 7 · Meta × JumpTo interplay — anchored vs unanchored perturbations

**Lesson of the class**: where do upstream perturbations go? (1) with a plain straight
tail there is no anchor — the endpoint drifts; (2) a `jumpto!` anchor pins the endpoint
while its connector absorbs the slack; (3) `:T_K` on the `jumpto!` connector expands the
connector itself without moving the anchor. Overlays: baseline black, modified red,
lengths and Δ% in the legend.
""")

# ╔═╡ e4ae7589-8731-5293-9996-106fb0e55117
Markdown.parse(raw"""
### 7.1 · S-curve + straight tail: downstream drifts

Salient: `MetaMul(:radius, 1.25)` on both bends; the straight tail is authored relative
to the fiber, so the whole tail shifts (~10% length growth, endpoint separates).
""")

# ╔═╡ a263a79c-9760-5590-b585-6ff4dabbc741
inline_plot(let
    pb = PathBuilder()
    straight!(pb; length = 0.3)
    bend!(pb; radius = 0.5, angle = π / 2, axis_angle = 0.0)
    bend!(pb; radius = 0.5, angle = π / 2, axis_angle = π)
    straight!(pb; length = 2.1)
    baseline = build(pb)

    pb = PathBuilder()
    straight!(pb; length = 0.3)
    bend!(pb; radius = 0.5, angle = π / 2, axis_angle = 0.0, meta = [MetaMul(:radius, 1.25)])
    bend!(pb; radius = 0.5, angle = π / 2, axis_angle = π,   meta = [MetaMul(:radius, 1.25)])
    straight!(pb; length = 2.1)
    modified = Fiber(pb; cross_section = DEMO_XS, T_ref_K = DEMO_T_K).path

    dh_overlay_compare(baseline, modified; legend = :bottomright,
        title = "S-curve + straight tail: no anchor — downstream drifts")
end)

# ╔═╡ 11709c35-4584-5b12-ab52-339a2df1ff74
Markdown.parse(raw"""
### 7.2 · S-curve + JumpTo: the anchor pins the endpoint

Salient: the same S-curve ends in a `jumpto!` to a fixed waypoint (placed so the
baseline totals 4.000 m); a stronger `MetaMul(:radius, 1.5)` swings the interior
wide, yet the endpoint stays pinned — the connector absorbs the slack.
""")

# ╔═╡ d129d6aa-7f32-550a-bf26-bfbcfc4d34b9
inline_plot(let
    probe = PathBuilder()
    straight!(probe; length = 0.3)
    bend!(probe; radius = 0.5, angle = π / 2, axis_angle = 0.0)
    bend!(probe; radius = 0.5, angle = π / 2, axis_angle = π)
    straight!(probe; length = 0.3)
    pre = build(probe)
    p_end = end_point(pre)
    anchor = (p_end[1], p_end[2], p_end[3] + (4.0 - path_length(pre)))

    pb = PathBuilder()
    straight!(pb; length = 0.3)
    bend!(pb; radius = 0.5, angle = π / 2, axis_angle = 0.0)
    bend!(pb; radius = 0.5, angle = π / 2, axis_angle = π)
    straight!(pb; length = 0.3)
    jumpto!(pb; point = anchor)
    baseline = build(pb)

    pb = PathBuilder()
    straight!(pb; length = 0.3)
    bend!(pb; radius = 0.5, angle = π / 2, axis_angle = 0.0, meta = [MetaMul(:radius, 1.5)])
    bend!(pb; radius = 0.5, angle = π / 2, axis_angle = π,   meta = [MetaMul(:radius, 1.5)])
    straight!(pb; length = 0.3)
    jumpto!(pb; point = anchor)
    modified = Fiber(pb; cross_section = DEMO_XS, T_ref_K = DEMO_T_K).path

    dh_overlay_compare(baseline, modified;
        title = "S-curve + JumpTo: anchor pins the endpoint, connector absorbs slack")
end)

# ╔═╡ 599c5018-aa7f-59b3-8dff-55984e5a513a
Markdown.parse(raw"""
### 7.3 · Expansion at a fixed target

Warming the lead and connector by 1 K adds glass length while the waypoint stays fixed.
The upper panel shows both centerlines at true scale. The lower panel resolves their
separation in micrometers, comparing points at the same fraction of each segment's arc
length. The displacement peaks inside the connector and returns to zero at the waypoint.
""")

# ╔═╡ ca97d702-39d2-5b6e-9f35-32a5ba5424a4
inline_plot(let
    function fixed_waypoint_path(ΔT)
        pb = PathBuilder()
        temperature = [MetaAdd(:T_K, ΔT)]
        straight!(pb; length = 0.5, meta = temperature)
        jumpto!(pb; point = (1.0, 0.0, 0.5), incoming_tangent = (1.0, 0.0, 0.0),
                meta = temperature)
        return Fiber(pb; cross_section = DEMO_XS, T_ref_K = DEMO_T_K).path
    end
    dh_expansion_compare(fixed_waypoint_path(0.0), fixed_waypoint_path(1.0))
end)

# ╔═╡ 8f177b7c-06cf-5027-a4d1-cb0fcd7bee04
Markdown.parse(raw"""
## 8 · Connectors — 3D scenes

The §6 lessons in 3D, plus what a connector does after a bend. Connector red,
fixed segments green, variants offset along +x.
""")

# ╔═╡ 8aee3687-9aa4-537e-8c70-f6980d12070f
Markdown.parse(raw"""
### 8.1 · JumpTo point and landing sweeps (global frame)
""")

# ╔═╡ eeb624a0-80df-5e1f-a8d5-0212954a5700
inline_plot(let
    dh_variant_row([("z = $(z)", jumpto_point_path((0.0, 0.0, z)), [2]) for z in (1.3, 1.6, 2.0)];
                   spacing = 2.5, title = "JumpTo(point = (0, 0, z)) — axial sweep")
end)

# ╔═╡ 6a0ec58a-d5f2-5d45-a01d-65d3d9c8e1ff
inline_plot(let
    dh_variant_row([("x = $(x)", jumpto_point_path((x, 0.0, 1.5)), [2]) for x in (0.0, 0.3, 0.6)];
                   spacing = 2.5, title = "JumpTo(point = (x, 0, 1.5)) — transverse sweep")
end)

# ╔═╡ 7bda4d14-44b5-5888-a2df-b6c5cf3f1ab9
inline_plot(let
    dh_variant_row(
        [("incoming = (+1,0,0)",    jumpto_tangent_path((1.0, 0.0, 0.0)),                  [2]),
         ("incoming = (0,0,+1)",    jumpto_tangent_path((0.0, 0.0, 1.0)),                  [2]),
         ("incoming = (-1,0,1)/√2", jumpto_tangent_path((-1 / sqrt(2), 0.0, 1 / sqrt(2))), [2])];
        spacing = 2.5, title = "JumpTo — incoming tangent (global frame)")
end)

# ╔═╡ 81282bf7-2a5f-5725-b747-6a470bcc2b15
Markdown.parse(raw"""
### 8.2 · After a bend: the target stays global

**Lesson**: a `jumpto!` target is **global** and does not rotate with the path. The same
three destinations, authored after a straight (first scene) and after a 90° bend (second
scene), land on the same global points; only the connector between changes. The
orange/cyan arrows mark the construction frame at each connector entry — the bend
rotates it, the targets ignore it.
""")

# ╔═╡ 786be66b-472b-54c9-8224-3253ce006e95
inline_plot(let
    dh_variant_row(
        [("dest = (1.0, 0, 1.5)", jumpto_point_path((1.0, 0.0, 1.5)), [2]),
         ("dest = (1.3, 0, 1.5)", jumpto_point_path((1.3, 0.0, 1.5)), [2]),
         ("dest = (0.5, 0, 2.0)", jumpto_point_path((0.5, 0.0, 2.0)), [2])];
        spacing = 3.5, show_local_frame = true,
        title = "JumpTo after a straight — point in the GLOBAL frame")
end)

# ╔═╡ 8b45c4e3-b261-5451-97e0-3cdd3c6296de
inline_plot(let
    function jumpto_after_bend_path(point)
        pb = PathBuilder()
        straight!(pb; length = 1.0)
        bend!(pb; radius = 0.5, angle = π / 2, axis_angle = 0.0)
        jumpto!(pb; point = point, min_bend_radius = 0.10)
        straight!(pb; length = 1.0)
        return build(pb)
    end

    dh_variant_row(
        [("dest = (1.0, 0, 1.5)", jumpto_after_bend_path((1.0, 0.0, 1.5)), [3]),
         ("dest = (1.3, 0, 1.5)", jumpto_after_bend_path((1.3, 0.0, 1.5)), [3]),
         ("dest = (0.5, 0, 2.0)", jumpto_after_bend_path((0.5, 0.0, 2.0)), [3])];
        spacing = 3.5, show_local_frame = true,
        title = "JumpTo after a 90° bend — the same GLOBAL points")
end)

# ╔═╡ bbd53245-b328-5d38-8fe3-33c743f3aaa2
Markdown.parse(raw"""
### 8.3 · A connector matches tangent, not curvature

**Lesson**: a `jumpto!` connector is a tangent-continuous arc–straight–arc connector — it leaves along the incoming tangent,
but its entry curvature comes from its own solve, not from the preceding bend's
κ = 1/R. The printout reads κ just before and just after the join: the curvature jumps
there, by an amount set by where the bend hands over to the connector.
""")

# ╔═╡ da1a602e-d33e-5630-9adf-76089273bde2
inline_plot(let
    function g1_after_bend_path(R_bend)
        pb = PathBuilder()
        bend!(pb; radius = R_bend, angle = π / 4, axis_angle = 0.0)
        jumpto!(pb; point = (0.9, 0.0, 0.6), incoming_tangent = (1.0, 0.0, 0.0))
        straight!(pb; length = 1.0)
        return build(pb)
    end

    for R in (0.30, 0.50, 0.80)
        path   = g1_after_bend_path(R)
        s_join = path.u0[2]                    # where segment 2, the connector, starts
        println("R = $(R):  κ before the join = ",
                round(curvature(path, s_join - 1e-6); digits = 3), " 1/m,  κ after = ",
                round(curvature(path, s_join + 1e-6); digits = 3), " 1/m")
    end

    dh_variant_row(
        [("R = 0.30 (κ_in ≈ 3.33)", g1_after_bend_path(0.30), [2]),
         ("R = 0.50 (κ_in = 2.00)", g1_after_bend_path(0.50), [2]),
         ("R = 0.80 (κ_in = 1.25)", g1_after_bend_path(0.80), [2])];
        spacing = 3.0,
        title = "JumpTo after a bend — tangent continuous, curvature not inherited")
end)

# ╔═╡ 9d4897be-5aba-513e-bc7d-152d1eae7b69
Markdown.parse(raw"""
### 8.4 · Routing in 3D
""")

# ╔═╡ e62dab7d-7c06-571e-a163-8a6506599225
inline_plot(let
    dh_variant_row([("composite", routing, [2, 4, 6])];
                   spacing = 0.0, title = "JumpTo routing — serpentine (3D view)")
end)

# ╔═╡ b14a53f7-693e-52bb-a168-df1632389745
Markdown.parse(raw"""
## 9 · Temperature uncertainty and polarization

Two helices share one sinusoidal material spin profile. Only the first helix carries a temperature offset. A terminal connector brings every realization to the same lab port.
""")

# ╔═╡ f49cad31-0cc9-5e83-8780-ba8163fa1ef0
begin
    function mcm_demo_fiber(ΔT_K; turns=12)
        # One spin run over the whole path: sinusoidal, amplitude 1 rad/m, period 100 m.
        pb = PathModel()

        straight!(pb; length = 5.0)
        helix!(pb; radius = 0.025, pitch = 0.05, turns = turns,
               axis_angle = 0.0,
               meta = AbstractMeta[Nickname("temperature-sensitive helix"),
                                   MetaAdd(:T_K, ΔT_K)])
        straight!(pb; length = 5.0, meta = [Nickname("spacer")])
        helix!(pb; radius = 0.025, pitch = 0.05, turns = turns,
               axis_angle = 0.0, meta = [Nickname("reference helix")])
        straight!(pb; length = 5.0, meta = [Nickname("lead-out")])
        labframe!(pb)
        return FiberModel(pb; cross_section = SMF28(), T_ref_K = 290.0,
            spin=(offset=0.0, amplitude=1.0, wavenumber=2π/100, phase=0.0))
    end
    function temperature_samples(n; static=false)
        draw, offsets = sample_input("temperature_offset_K", Uniform(-5,5), n)
        problem = PropagationProblem(mcm_demo_fiber(static ? StaticParticles(offsets.particles) : offsets), PATH_λ_M; quantities=(:J,))
        result = solve(problem; uncertainty=draw)
        (temperature=offsets.particles .+ (290 - 273.15), stokes=dh_stokes_ensemble(result.J))
    end
end

# ╔═╡ 08642690-03c0-5dd6-a614-2eaedfabf392
Markdown.parse(raw"""
### 9.1 · Output angle and Stokes components

The 50 temperature offsets are stored as `StaticParticles`. They sample a uniform ±5 K range.
""")

# ╔═╡ 30bd33d4-1d94-578a-a9e2-e3f0f2a01f87
inline_plot(let
    x = temperature_samples(50; static=true)
    dh_temperature_ptf_row(x.temperature, x.stokes; title="Temperature response · 50 fibers")
end)

# ╔═╡ 2f7d45d7-ca68-560d-b9b3-d5094de39387
Markdown.parse(raw"""
### 9.2 · Equatorial projection

The 150 temperature samples use dynamic `Particles`. On the full equatorial disk their output states cluster near a single point. The angle plot above it resolves the drift.
""")

# ╔═╡ da260d09-c69f-5381-bf08-601388ce60ad
inline_plot(let
    x = temperature_samples(150)
    dh_temperature_scatter_row(x.temperature, x.stokes; title="Temperature response · 150 fibers")
end)

# ╔═╡ 020ffee1-6aaf-5ed5-a4f0-58363929757a
Markdown.parse(raw"""
## 10 · Cost of uncertainty

Compare a scalar fiber with 20 dynamic particles and static ensembles of 20 and 40. The two 20-sample cases use the same offsets. Each timing uses the same inputs. The first measurement can include compilation. The second reports the fastest of three warmed runs.
""")

# ╔═╡ 118073b7-18be-555d-98c3-ed9455abc298
begin
    function time_temperature_cases(; rebuild)
        map([("Scalar",0), ("Dynamic 20",20), ("Static 20",20), ("Static 40",40)]) do (label,n)
            draw, offset = n == 0 ? (nothing, 0.0) : sample_input("offset_K", Uniform(-5,5), n)
            values = startswith(label,"Static") ? StaticParticles(offset.particles) : offset
            model = mcm_demo_fiber(values; turns=8)
            fiber = solve(model; uncertainty=draw)
            problem = PropagationProblem(rebuild ? model : fiber, PATH_λ_M; quantities=(:J,))
            run() = solve(problem; uncertainty=draw)
            first_ms = 1000 * @elapsed run()
            steady_ms = minimum(1000 * (@elapsed run()) for _ in 1:3)
            (; label, n_particles=n, first_ms, steady_ms)
        end
    end
end

# ╔═╡ 1b4877bd-c64a-52ad-994a-e9ca44c44802
Markdown.parse(raw"""
### 10.1 · Propagation on a realized fiber
""")

# ╔═╡ 43cace87-a7a5-5c64-8229-552f12dfb25a
propagation_timings = time_temperature_cases(; rebuild=false);

# ╔═╡ bb74a0d1-28c9-51d6-8247-289a44ffb8a5
inline_plot(dh_benchmark_chart(propagation_timings; title="Propagation on a realized fiber"))

# ╔═╡ 058fe6e8-1232-5a3e-a5d9-72025101a1c5
dh_benchmark_table(propagation_timings)

# ╔═╡ e5b321d1-2d6c-5b67-a33d-10cf8e570c2e
Markdown.parse(raw"""
### 10.2 · Build and propagate
""")

# ╔═╡ d9616c16-3029-580c-8380-75bf59b05196
build_and_propagate_timings = time_temperature_cases(; rebuild=true);

# ╔═╡ 7627047e-485f-530f-b1ee-f6a9f12abb6c
inline_plot(dh_benchmark_chart(build_and_propagate_timings; title="Build and propagate"))

# ╔═╡ 65980616-d6d6-5481-b82c-8c06cf2afc92
dh_benchmark_table(build_and_propagate_timings)

# ╔═╡ 33227c38-0d70-5de7-8467-38bf02dfa8e5
Markdown.parse(raw"""
## 11 · Bend axis in the transported (Bishop) frame

### 11.1 · Reading a bend axis

The bend's `axis_angle` sets its plane in the construction frame. In the transported
frame, the bend axis makes an angle measured from the first Bishop vector toward the
curvature vector. For a 120° bend orientation, the blue glyphs follow the first Bishop
vector along the entire route. Red glyphs show the direction of curvature on the arc.
""")

# ╔═╡ 21704637-968d-5d57-8ad2-a7f1c8d0536d
begin
    # A circular SMF-like step-index fiber; only the bend geometry matters here.
    bend_xs = StepIndexCrossSection(
        SilicaGermaniaGlass(0.036), SilicaGermaniaGlass(0.0), 8.2e-6, 125e-6;
        manufacturer = "Corning", model_number = "SMF-like (bend-axis demo)")

    # straight lead-in → single 90° bend at the authored axis_angle → straight lead-out.
    function bend_axis_fiber(axis_angle)
        pb = PathBuilder()
        straight!(pb; length = 0.05, meta = [Nickname("lead-in")])
        bend!(pb;     radius = 0.05, angle = π / 2, axis_angle = axis_angle,
                      meta = [Nickname("bend")])
        straight!(pb; length = 0.05, meta = [Nickname("lead-out")])
        return Fiber(pb; cross_section = bend_xs, T_ref_K = 297.15)
    end
end

# ╔═╡ 659387d6-ba0d-5b15-8744-a212ec73376e
inline_plot(let
    # One representative orientation, built with bend_axis_fiber from the cell above.
    aa_demo = 2π / 3
    fib = bend_axis_fiber(aa_demo)
    p   = fib.path
    L   = path_length(p)

    # Faint centerline.
    ss = range(0.0, L; length = 241)
    cx = [Float64(position(p, s)[1]) for s in ss]
    cy = [Float64(position(p, s)[2]) for s in ss]
    cz = [Float64(position(p, s)[3]) for s in ss]

    sg = range(1e-4, L - 1e-4; length=25)
    rs = [position(p,s) for s in sg]
    dh_frame_scene([("centerline","#bbbbbb",cx,cy,cz)],
        [("Bishop e1","#5aa0ff",rs,[bishop_e1(p,s) for s in sg],0.012),
         ("Curvature","#e15555",rs,[curvature_vector(p,s) for s in sg],0.012)];
        title="Bend orientation · 120°")
end)

# ╔═╡ d69eafc4-7a34-5ba4-bb3f-4cd5e9eebfd8
Markdown.parse(raw"""
### 11.2 · Two sequential bends: discontinuous curvature, continuous Bishop frame

The path below chains two 90° bends back-to-back, each authored in a different bend
plane (`axis_angle = 0` for Bend 1, `axis_angle_2` for Bend 2). At the junction
between them the **curvature vector jumps instantaneously** — the fiber kinks from one
bend plane into another with no smooth transition.

The **Bishop (parallel-transport) frame does not jump**. `bishop_e1` and `bishop_e2`
are carried forward continuously through the junction: the frame light "sees" on
entering Bend 2 is exactly the frame that exited Bend 1. The discontinuity is purely
in the *direction of bending* (`k⃗`), not in the propagation-frame axes (`bishop_e1`,
`bishop_e2`) the solver uses to express birefringence.
""")

# ╔═╡ 8b74c9db-af12-5aab-8299-b5256b29b18d
begin
    # Two sequential 90° bends with independently authored axis_angle values.
    # axis_angle_2 controls the plane of Bend 2; Bend 1 is fixed at axis_angle = 0.
    function two_bend_fiber(axis_angle_2)
        pb = PathBuilder()
        straight!(pb; length = 0.05, meta = [Nickname("Straight")])
        bend!(pb;     radius = 0.05, angle = π / 2, axis_angle = 0,
                      meta = [Nickname("Bend 1")])
        bend!(pb;     radius = 0.05, angle = π / 2, axis_angle = axis_angle_2,
                      meta = [Nickname("Bend 2")])
        straight!(pb; length = 0.05, meta = [Nickname("Straight")])
        return Fiber(pb; cross_section = bend_xs, T_ref_K = 297.15)
    end
end

# ╔═╡ c0371d0c-8068-52c2-a9f3-b30423a2541f
inline_plot(let
    # Build with Bend 2 rotated 90° relative to Bend 1.
    aa2_demo = π / 2
    fib2 = two_bend_fiber(aa2_demo)
    p2   = fib2.path
    L2   = path_length(p2)

    # Centerline samples.
    ss2  = range(0.0, L2; length = 241)
    xs2  = [Float64(position(p2, s)[1]) for s in ss2]
    ys2  = [Float64(position(p2, s)[2]) for s in ss2]
    zs2  = [Float64(position(p2, s)[3]) for s in ss2]

    # Glyph sample points.
    sg2  = range(1e-4, L2 - 1e-4; length = 30)
    rs2  = [Float64.(position(p2, s))         for s in sg2]
    e1s2 = [Float64.(bishop_e1(p2, s))        for s in sg2]
    ks2  = [Float64.(curvature_vector(p2, s)) for s in sg2]

    dh_frame_scene(
        [("centerline", "#bbbbbb", xs2, ys2, zs2)],
        [("Bishop e1",    "#5aa0ff", rs2, e1s2, 0.012),
         ("Curvature", "#e15555", rs2, ks2,  0.012)];
        title = "Two bends in perpendicular planes")
end)

# ╔═╡ d2a41f5f-97b7-5b98-8a86-150a45bfd9fd
Markdown.parse(raw"""
## 12 · Length-changing metadata
""")

# ╔═╡ 817ef763-8223-55f7-ae18-97fe40b2845b
Markdown.parse(raw"""
### 12.1 · Ensemble and scalar rebuilds

The same ten temperature offsets drive an ensemble and ten independent scalar calculations. Compare DGD and Jones matrices after the terminal lab connector.
""")

# ╔═╡ bd6d6a10-5f25-5065-bcfa-b8c7a594378c
begin
    LEN_XS = StepIndexCrossSection(
        SilicaGermaniaGlass(0.036),
        SilicaGermaniaGlass(0.0),                 # pure silica cladding → defined CTE
        8.2e-6, 125e-6;
        ellipticity_axis_ratio = 1.03,    # slight ellipticity → clean linear birefringence
        ellipticity_axis_angle = 0.4,
    )
    LEN_T_REF = 297.15
    LEN_λ     = 1550e-9

    thermal_fiber(ΔT) = begin
        pb = PathModel()
        straight!(pb; length = 0.5, twist = 4.0, meta = [MetaAdd(:T_K, ΔT)])
        bend!(pb; radius = 0.06, angle = π/2, axis_angle = 0.3, twist = 2.0,
              meta = [MetaAdd(:T_K, ΔT)])
        straight!(pb; length = 0.3, meta = [MetaAdd(:T_K, ΔT)])
        labframe!(pb)
        FiberModel(pb; cross_section = LEN_XS, T_ref_K = LEN_T_REF)
    end

    function compare_rebuilds(build_model)
        draw, offsets = sample_input("offset_K", Uniform(-5,2), 10)
        problem(offset) = PropagationProblem(build_model(offset), LEN_λ; quantities=(:J,:dgd))
        ensemble = solve(problem(offsets); uncertainty=draw)
        scalar = [solve(problem(t)) for t in offsets.particles]
        residual = [maximum(abs(complex(real(z).particles[i],imag(z).particles[i])-w)
                            for (z,w) in zip(ensemble.J,scalar[i].J)) for i in eachindex(scalar)]
        dh_gold_standard_row(offsets.particles, ensemble.dgd.particles .* 1e15,
            [r.dgd*1e15 for r in scalar], residual; xlab="Temperature offset (K)", ylab="DGD (fs)")
    end
end

# ╔═╡ a41cfc02-2c6d-505c-b9aa-d06017759817
inline_plot(compare_rebuilds(thermal_fiber))

# ╔═╡ 51ace113-a648-50fd-9dfe-8873987ff5b9
Markdown.parse(raw"""
### 12.2 · Axial tension changes optical length

Compare the phase of a tensioned straight fiber at its realized and nominal lengths. For the Jones check, solve an equivalent straight of the measured length with a coincident lab port. Its constant generator gives the analytic transfer matrix exp(GL).
""")

# ╔═╡ 8f3e1674-4b48-5f93-82c3-9e7d5a051034
let
    p = PathModel()
    straight!(p; length=1.0, meta=[MetaAdd(:tension,0.8)])
    m = FiberModel(p; cross_section=LEN_XS, T_ref_K=LEN_T_REF)
    s = solve(PropagationProblem(m, LEN_λ; quantities=(:phase,)))
    β = propagation_constant(LEN_XS, LEN_λ, LEN_T_REF)
    L = path_length(s.fiber.path)
    # A circular bend term vanishes on a straight. Its equivalent optical path has
    # the same cross section, temperature, and realized length, with lab axes at both ends.
    optical_path = PathModel()
    straight!(optical_path; length=L)
    labframe!(optical_path; point=(L,0,0))
    equivalent = FiberModel(optical_path; cross_section=LEN_XS, T_ref_K=LEN_T_REF)
    J = solve(PropagationProblem(equivalent,LEN_λ; quantities=(:J,))).J
    G = generator_K(s.fiber,LEN_λ)(L/2)
    (; length_m=L, phase_rad=s.phase, physical_phase_error_rad=s.phase-β*L,
       nominal_phase_error_rad=s.phase-β, physical_J_error=norm(J-exp(G*L)),
       nominal_J_error=norm(J-exp(G*1.0)))
end

# ╔═╡ 1107f45f-8f65-5976-b196-97dacea7b2d4
Markdown.parse(raw"""
### 12.3 · Rebuilds with a solved connector

A second fixed waypoint tests whether ensemble propagation follows each realization’s strained connector.
""")

# ╔═╡ 263477f9-595f-5558-a917-f8c3d91b38e5
begin
    connector_fiber(ΔT) = begin
        pb = PathModel()
        straight!(pb; length = 0.3, meta = [MetaAdd(:T_K, ΔT)])
        bend!(pb; radius = 0.1, angle = π/2, axis_angle = 0.0, meta = [MetaAdd(:T_K, ΔT)])
        straight!(pb; length = 0.2, meta = [MetaAdd(:T_K, ΔT)])
        jumpto!(pb; point = (2.0, 1.0, 0.5), incoming_tangent = (1.0, 0.0, 0.0))
        labframe!(pb)
        FiberModel(pb; cross_section = LEN_XS, T_ref_K = LEN_T_REF)
    end
end

# ╔═╡ 5a642cd4-82d8-5d21-9cb6-e99e668780ae
inline_plot(compare_rebuilds(connector_fiber))

# ╔═╡ 6709ddc0-03b9-56d3-9046-7df65f7790e8
Markdown.parse(raw"""
## 13 · Wavelength and parameter sweeps

The straight fiber between adjacent paddles spans four paddle diameters. In the
34 mm radius controller shown below, each gap is 272 mm. Solve once per wavelength
on each realized fiber to obtain its delay, common phase, and Jones matrix.
""")

# ╔═╡ 83ea30d3-e504-5427-b8f8-9cc9600563e5
begin
    function paddle_model(radius; middle_radius = radius)
        spacing = 4 * (2 * radius)
        lead = 0.2
        pb = PathModel()
        straight!(pb; length = lead)
        bend!(pb; radius, angle = 2π * 2, axis_angle = 0.0)
        straight!(pb; length = spacing)
        bend!(pb; radius = middle_radius, angle = 2π * 4, axis_angle = π / 4)
        straight!(pb; length = spacing)
        bend!(pb; radius, angle = 2π * 2, axis_angle = π / 2)
        straight!(pb; length = lead)
        labframe!(pb; point = (2 * lead + 2 * spacing, 0.0, 0.0))
        return FiberModel(pb; cross_section = SMF28(ellipticity_axis_ratio = 1.005),
                          T_ref_K = DEMO_T_K)
    end
    function paddle_sweep(fiber, wavelengths_nm)
        [solve(PropagationProblem(fiber, nm*1e-9; quantities=(:J,:dgd,:phase))) for nm in wavelengths_nm]
    end
end

# ╔═╡ e5e7c762-0926-5683-b857-307168de6a1f
inline_plot(let
    p = inspect(solve(paddle_model(0.034)); λ_m = PATH_λ_M, input_state = D(),
                title = "Three-paddle controller")
    p.layout[:scene][:camera] = PlotlyBase.attr(eye = (x = 0.10, y = -1.2, z = 0.55))
    p
end)

# ╔═╡ 3a823ff5-2034-5d50-8140-31d43ab97f1e
Markdown.parse(raw"""
### 13.1 · Differential group delay vs wavelength

Compare two controllers whose paddles have radii of 16 mm and 34 mm.
""")

# ╔═╡ a9606f3a-2efc-53b6-8b59-9442c9063f68
begin
    wavelengths_nm = collect(1500:5:1600)
    paddle_runs = [paddle_sweep(solve(paddle_model(r)), wavelengths_nm)
                   for r in (0.034, 0.016)]
    radius_labels = ["34 mm" "16 mm"]
end

# ╔═╡ 3c274189-ce22-5104-be46-825bc5a2858c
Plots.plot(wavelengths_nm, hcat([[s.dgd*1e15 for s in run] for run in paddle_runs]...);
    xlabel="Wavelength (nm)", ylabel="DGD (fs)", label=radius_labels, linewidth=2)

# ╔═╡ 93fd3846-8d06-5188-995e-43f305947d20
Markdown.parse(raw"""
### 13.2 · Uncertainty in the middle paddle

The middle paddle radius varies while both spacings stay fixed at four diameters of
the 25 mm radius outer paddles. The lines show the median output Stokes components for
a horizontal launch. The shaded intervals span the 10th to 90th percentiles.
""")

# ╔═╡ df07fa78-4895-5688-8467-83308cb35583
begin
    cloud_nm = collect(range(1450,1650; length=15))
    cloud_states = let
        group, radius = sample_input("middle_radius_m", Uniform(0.015,0.035), 20)
        fiber = solve(paddle_model(0.025; middle_radius = radius); uncertainty = group)
        [dh_stokes_ensemble(s.J) for s in paddle_sweep(fiber,cloud_nm)]
    end
end

# ╔═╡ 39c23a65-9349-5fe5-9397-0f78b3c34e6d
let
    p = Plots.plot(xlabel="Wavelength (nm)", ylabel="Normalized Stokes component", ylim=(-1.05,1.05))
    for (component,label) in ((:s2,"S₂"),(:s3,"S₃"))
        samples = getproperty.(cloud_states, component)
        m = median.(samples)
        Plots.plot!(p, cloud_nm, m; ribbon=(m .- quantile.(samples,0.1),quantile.(samples,0.9) .- m),
                    label, linewidth=2, fillalpha=0.15)
    end
    p
end

# ╔═╡ 87fc6372-c1d3-5c8c-ae16-402579b7c43d
Markdown.parse(raw"""
### 13.3 · Output on the Poincaré sphere

Each point represents a wavelength. The line traces the output state of a horizontally polarized launch.
""")

# ╔═╡ 6af67535-81ae-5e14-8c66-522def74f125
inline_plot(let
    trajectories = map(paddle_runs,vec(radius_labels)) do run,label
        st = [dh_jones_to_stokes(s.J) for s in run]
        (; name=label, s1=getproperty.(st,:s1), s2=getproperty.(st,:s2),
           s3=getproperty.(st,:s3), param=wavelengths_nm)
    end
    dh_poincare_sphere(trajectories; title="Output states across the wavelength sweep", colorbar_title="λ (nm)")
end)

# ╔═╡ dd203c1f-6e46-517b-bbe6-ee2f93fdf325
Markdown.parse(raw"""
### 13.4 · Polarization ellipses

The real transverse field traces one ellipse per optical cycle. Three wavelengths show how each controller changes the output.
""")

# ╔═╡ 1ebd9856-9824-57d4-b56b-5c340453bc56
let
    angles = range(0,2π; length=121)
    panels = map(paddle_runs,vec(radius_labels)) do run,label
        p = Plots.plot(aspect_ratio=:equal, xlabel="Horizontal field", ylabel="Vertical field",
                       xlim=(-1,1),ylim=(-1,1), title=label, legend=:outerbottom)
        for i in (1,11,21)
            h,v = run[i].J[:,1]
            Plots.plot!(p,real.(h .* cis.(angles)),real.(v .* cis.(angles));label="$(wavelengths_nm[i]) nm")
        end
        p
    end
    Plots.plot(panels...;layout=(1,2),size=(800,470))
end

# ╔═╡ 48284361-e75e-50cb-8b1d-37f3867789ca
Markdown.parse(raw"""
### 13.5 · Equatorial projection and particle cloud

At the middle wavelength, each dot represents one radius draw. The equatorial view discards S₃. Rotate the 3D view to see the spread in that direction.
""")

# ╔═╡ be59c0e0-74d2-55c8-a4a6-128800387a44
let
    st = cloud_states[8]
    θ = range(0,2π;length=181)
    p = Plots.plot(cos.(θ),sin.(θ); aspect_ratio=:equal,label="",color=:gray,
                   xlim=(-1.05,1.05),ylim=(-1.05,1.05),xlabel="S₁",ylabel="S₂")
    Plots.scatter!(p,st.s1,st.s2;label="",markersize=4)
end

# ╔═╡ c6e9495d-b1bb-5ffe-bd5d-89e937458a5a
inline_plot(let
    st = cloud_states[8]
    p = dh_poincare_sphere([];title="Output states at 1550 nm")
    push!(p.data, PlotlyBase.scatter3d(x=st.s1,y=st.s2,z=st.s3,mode="markers",
        marker=PlotlyBase.attr(color="#44b9df",size=4),showlegend=false))
    p
end)

# ╔═╡ 34d0cc77-ad8f-56c8-bb28-62ce48a4263d
Markdown.parse(raw"""
### 13.6 · Cross-section report

Optical and geometric properties for an SMF-28 cross section with axis ratio 1.005.
""")

# ╔═╡ 854656a1-31a5-59e9-ade5-f68eaf41375a
paddle_report = cross_section_report(SMF28(ellipticity_axis_ratio=1.005, ellipticity_axis_angle=0.3))

# ╔═╡ f56276bb-cb1c-50a3-9230-29cffb1c3c33
Plots.plot(paddle_report; size=(760,380), margin=5Plots.mm)

# ╔═╡ c30986cf-6147-571d-bf3f-3ce27b1f1144
Markdown.parse(raw"""
### 13.7 · Delay and common phase

The 34 mm controller uses two vertical axes on one wavelength grid. Blue shows DGD against the left scale and red shows common phase against the right.
""")

# ╔═╡ 166ad4ad-3abe-5ea3-93f2-1c30a785c087
let
    run = first(paddle_runs)
    p = Plots.plot(wavelengths_nm,[s.dgd*1e15 for s in run]; xlabel="Wavelength (nm)",
                   ylabel="DGD (fs)", color=:steelblue, yguidefontcolor=:steelblue,
                   label="", lw=2, size=(740,430), right_margin=17Plots.mm)
    Plots.plot!(Plots.twinx(p),wavelengths_nm,[s.phase/1e6 for s in run];
                ylabel="Common phase (Mrad)", yguidefontcolor=:firebrick,
                color=:firebrick, grid=false, label="", lw=2)
    p
end

# ╔═╡ e23ab1a7-b0ec-5cea-ab08-d8b14f179473
Markdown.parse(raw"""
## 14 · Path geometry through plot

The geometry recipe draws the centerline and overlays for segment boundaries, endpoints, and transported frames.
""")

# ╔═╡ ebf63df4-302a-5609-9349-e0d35df3f97a
begin
    function elbow_builder()
        pb = PathBuilder()
        straight!(pb; length = 0.20, meta = [Nickname("lead-in")])
        bend!(pb; radius = 0.05, angle = π / 2, axis_angle = 0.0,
              meta = [Nickname("quarter bend")])
        straight!(pb; length = 0.15, meta = [Nickname("run-out")])
        return pb
    end

    elbow = Fiber(elbow_builder(); cross_section = SMF28())
end

# ╔═╡ 515cb308-f61a-5c8a-8238-1351eadcb43d
let
    Plots.plot(elbow; title = "plot(fiber) — 3D centerline")
end

# ╔═╡ e8650e00-004a-5d5d-a7c9-5e98976e212f
Markdown.parse(raw"""
### 14.1 · Every accepted input draws the same picture

A `Fiber` and the geometry underneath it are the same curve, so all four accepted
inputs render identically. Reach for whichever one you already have in hand — you do
not have to `build` first just to look at something.
""")

# ╔═╡ ed0f336b-39cd-5824-ac54-1da718240562
begin
    # All four spellings of "this path", side by side with the built one.
    elbow_pb    = elbow_builder()
    elbow_built = build(elbow_pb)
    elbow_model = FiberModel(elbow_builder(); cross_section = SMF28())
end

# ╔═╡ e0a4cc82-348a-556c-b629-853a53ae50a5
let
    Plots.plot(Plots.plot(elbow_pb;    title = "Authored path"),
               Plots.plot(elbow_built; title = "Realized path");
               layout = (1, 2), size = (760, 380))
end

# ╔═╡ c29bbd3c-e767-577e-8705-ea953fec27c3
Markdown.parse(raw"""
### 14.2 · Appearance keywords

`segment_boundaries`, `endpoints`, and `labels` each toggle one overlay;
`arc_length_color` recolours the centerline by arc length `s` instead of a flat
colour; `s_range` restricts the drawn window to one stretch of the fiber. Ordinary
Plots.jl attributes (`title`, `size`, `camera`, …) pass straight through.
""")

# ╔═╡ 4be9215c-56a9-52b5-a15e-c354d5668546
begin
    bend_s_lo = 0.20                      # end of the lead-in
    bend_s_hi = 0.20 + 0.05 * (π / 2)     # end of the quarter bend
end

# ╔═╡ 181118a2-a745-5903-899c-77268cee4452
let
    Plots.plot(
        Plots.plot(elbow; title = "defaults"),
        Plots.plot(elbow; segment_boundaries = false, endpoints = false, labels = false,
                   title = "every overlay off"),
        Plots.plot(elbow; arc_length_color = true, title = "coloured by arc length s"),
        Plots.plot(elbow; s_range = (bend_s_lo, bend_s_hi), title = "s_range — the bend only"),
        layout = (2, 2), size = (780, 700))
end

# ╔═╡ f4226c63-91bf-5b17-a526-0808803b530a
Markdown.parse(raw"""
### 14.3 · `frame_at` — the transported frame at chosen arc lengths

Drag the plot to rotate the elbow. At each of the five arc lengths, `frame_at` draws
the tangent in orange, `bishop_e1` in blue, and `bishop_e2` in green. Follow the
triads through the bend to see how the transported frame turns continuously.
""")

# ╔═╡ 8c305146-c129-5dc5-8453-2df6527d6cf7
Plots.with(:plotly) do
    p = Plots.plot(elbow;
        frame_at = [bend_s_lo - 0.05, bend_s_lo, (bend_s_lo + bend_s_hi) / 2,
                    bend_s_hi, bend_s_hi + 0.05],
        title = "Transported frame across the bend", aspect_ratio = :equal,
        linecolor = :dimgray, yticks = [-0.04, 0.0, 0.04], size = (680, 490))
    inline_recipe_plot(p; eye = (x = 0.87, y = -1.38, z = 0.81))
end

# ╔═╡ cdfd74be-a5fd-5210-a3be-7eb93bbd2c69
Markdown.parse(raw"""
### 14.4 · An uncertain `FiberModel`: `particles = :swarm`

Geometry construction is scalar-only, so a *built* path never carries `Particles` —
an uncertain `FiberModel` is the only source of spread. By default (`particles =
:mean`) the recipe draws the nominal realization alone. `particles = :swarm` draws
individual realizations faintly behind it, capped by `max_cloud_points` (small here:
each realization is a full geometry build, not one more scatter point).

The fifteen radii here span 35–65 mm.
""")

# ╔═╡ 859367e5-1a68-574d-ad6e-5981ae09676c
let
    # An uncertain bend radius moves everything downstream of the bend.
    function wobbly_model()
        pb = PathBuilder()
        straight!(pb; length = 0.20, meta = [Nickname("lead-in")])
        bend!(pb; radius = Particles(collect(range(0.035,0.065; length=15))), angle = π / 2, axis_angle = 0.0,
              meta = [Nickname("uncertain bend")])
        straight!(pb; length = 0.15, meta = [Nickname("run-out")])
        return FiberModel(pb; cross_section = SMF28())
    end

    wobbly = wobbly_model()
    Plots.plot(
        Plots.plot(wobbly; title = "particles = :mean (default)"),
        Plots.plot(wobbly; particles = :swarm, max_cloud_points = 15,
                   title = "particles = :swarm"),
        layout = (1, 2), size = (760, 390))
end

# ╔═╡ 7da4967b-00cd-5763-87a9-c4eebfc164f9
Markdown.parse(raw"""
### 14.5 · Overlaying two paths

`plot!` overlays a second path on the same axes — the recipe extends the bounding
box to cover every path already drawn in the figure, so both stay fully in frame
regardless of overlay order. Use this to see a design change, not to compare
unrelated fibers.
""")

# ╔═╡ 8983a809-835f-55fd-b864-af4cbbd2f066
let
    function elbow_with_radius(R)
        pb = PathBuilder()
        straight!(pb; length = 0.20, meta = [Nickname("lead-in")])
        bend!(pb; radius = R, angle = π / 2, axis_angle = 0.0,
              meta = [Nickname("bend R = $R m")])
        straight!(pb; length = 0.15, meta = [Nickname("run-out")])
        return Fiber(pb; cross_section = SMF28())
    end

    Plots.plot(elbow_with_radius(0.12); title = "Bend radii of 120 mm and 30 mm")
    Plots.plot!(elbow_with_radius(0.03); labels = false)
end

# ╔═╡ 4eb8252d-3505-542f-a3ff-4e5629bece5a
Markdown.parse(raw"""
## 15 · Interactive path inspection

Scrub the arc-length slider to move the cursor and the transverse frame together. The readout follows the cursor.
""")

# ╔═╡ f74439a1-b54b-56a8-b662-d9b0df3708c2
Markdown.parse(raw"""
### 15.1 · The same elbow, now scrubbable

`inspect` takes the built path directly — `elbow_built` from §14.1. Drag the slider
and watch the cursor (black dot), its normal–binormal plane, and its T̂/N̂/B̂ triad
travel along the centerline while the readout below updates.
""")

# ╔═╡ a2d9d658-f141-5eb4-9cee-893df8ef38c9
inline_plot(let
    (inspect(elbow_built; title = "inspect(elbow_built)"))
end)

# ╔═╡ 7c1093b1-9a0c-5bee-8721-9bce8a9b9641
Markdown.parse(raw"""
### 15.2 · Reading curvature, torsion, and spin off the slider

A path with a helix section (nonzero curvature *and* geometric torsion — the
centerline actually leaves its own osculating plane there) and one spin run (a `spin!`
before the first segment, so it applies uniformly along the entire path) separates
the three readout quantities: `κ` and `τ_geom` turn on only inside the helix, while
`τ_spin` is constant everywhere — so `∫τ_spin ds` (and the red arrow) simply winds up
steadily as the slider advances, independent of the helix.
""")

# ╔═╡ 8fb68a7f-4a23-5393-b2f5-8b52a6934516
inline_plot(let
    function winding_path()
        pb = PathBuilder()
        spin!(pb; rate = 2π / 0.08)
        straight!(pb; length = 0.05, meta = [Nickname("lead-in")])
        helix!(pb; radius = 0.03, pitch = 0.02, turns = 1.0, axis_angle = 0.0,
               meta = [Nickname("helix turn")])
        straight!(pb; length = 0.08, meta = [Nickname("run-out")])
        return build(pb)
    end

    winding = winding_path()
    (inspect(winding; title = "κ and τ_geom only in the helix; τ_spin constant throughout",
            nsteps = 80))
end)

# ╔═╡ Cell order:
# ╟─d1074092-7ae7-5602-849b-4b0a1bea4ad0
# ╠═8a9c7962-169c-50b1-8708-d978e79aafb8
# ╠═499f6ca3-1905-4b35-913c-84ca483946ec
# ╠═3299ffba-cd76-54de-8bb9-197fb001d80b
# ╟─27b247d3-d942-5d3a-b85c-73c129ebe740
# ╠═f3a14345-6bcf-56c1-8a8f-202137a5c905
# ╠═dc9f71da-1266-5d77-a94a-65c7d10fc5f5
# ╠═eeba4f93-c85f-502a-9800-1cb6ff2973f3
# ╟─0ecade9d-a468-5dc5-978d-fb63a24e209f
# ╠═5e4c3e3e-b242-53b7-8377-a5dfc0d2dc2d
# ╟─85931616-1e67-58a7-a9f6-8484fa5eee88
# ╠═22d11141-20f7-5c0e-b640-95500a465efa
# ╠═809650dd-bc4d-58ef-ad13-6144bf954f36
# ╟─d4a910b7-69ec-5526-bbbc-f34def3b1c80
# ╟─916b3d71-866e-5f2c-a147-063cf19cf8fa
# ╠═68411f34-8c36-5552-b408-ff1ebbdab1af
# ╟─c9eb2987-eb97-5ff4-9c1f-98a4f2c9153f
# ╠═6342069f-f045-5e60-8914-bc384c467b9c
# ╟─06ff2cab-03f8-506e-a90a-5a0b2abd472f
# ╠═9e1f2ece-a90c-58c4-b51f-4b09c4b2c9ac
# ╟─8b087720-7b11-5308-a62a-ea841cda473c
# ╠═1bfc50c3-48c0-5396-b976-3b6f6494a1ab
# ╟─72dbc078-2952-5ce1-af8e-93720ee5757a
# ╠═4b266f16-7a5d-5038-bbf0-39a0d85108ec
# ╟─29ed5ffd-c9ed-5fbf-ab83-c004d3a6de1b
# ╠═e3a19aff-15cf-5593-87d5-b2a7e4d7ec48
# ╠═2a43b0ca-bf93-5360-b736-a2b6049011f9
# ╠═b0cae5d8-4657-55da-9daa-1d15d84d05f1
# ╟─d83911bd-85f9-5c86-b15f-c1ea5d3ad16b
# ╠═ecbf6ff2-7eb8-562d-b4d0-a250c3eb98dd
# ╠═020fd9db-ec69-5bda-952d-e1305b7331de
# ╠═1eaff998-7500-568d-b86f-5b0021ad5a8c
# ╟─c982646e-ad96-54ce-8027-bbba2f836df2
# ╠═df2e7529-e43b-5d3e-9c16-55c3ef5741d3
# ╠═b4f1a000-6648-5a79-b35c-3545a44c4ee5
# ╠═5b9cf312-748d-5a1c-876c-fe6b5f404acc
# ╠═09c8dc2f-c963-5cc2-8752-72d6ecc78451
# ╠═6254cc56-54c5-5e8b-9fab-4dfaf6c3101e
# ╠═115157ad-f9fc-5742-8fe9-d6f1a4e10ff0
# ╟─d75c6fba-3e1e-5c5e-86bd-198af75db492
# ╟─662648a5-a39f-589d-a434-5f632fb048e6
# ╠═ddaa990b-4842-591c-93b1-ca35a6305b0f
# ╟─e6d4c6d3-6226-5d2e-964c-c901c25b82ea
# ╠═82f988e7-114d-551d-9da0-7d578430f7b2
# ╟─718a1c0a-f0aa-51af-a8bc-ba6fc4edf3b4
# ╠═7f83d379-b199-54c0-aed4-e19b67713c87
# ╟─4e1c0bb3-257e-5d39-83f6-e7bfb4b078c2
# ╟─bb849070-51b3-5a61-b879-b666cf960cd2
# ╠═2232c508-ff44-5263-bcce-79ff36ed2bd0
# ╟─c482ae05-4649-5b03-9dea-e60702f2c8a1
# ╠═62c17193-8427-5214-a3f1-25b5bd8d8abb
# ╠═0c62e14a-a2ca-5497-ab03-80e3902b217d
# ╟─5c561ba5-8ef6-5b27-9d04-22f3e37c8ada
# ╠═e350643a-6ded-535f-9cf5-3006fdbef620
# ╠═60b2022a-98f7-5aa5-bf00-768f0a5a300e
# ╟─d67a7e8a-d67a-5b6e-949c-24921c1cfbd6
# ╠═89fb1efd-1005-503e-871d-ba4932f05771
# ╟─a1259cef-1416-54fd-b09b-ece1ae32c68a
# ╟─e4ae7589-8731-5293-9996-106fb0e55117
# ╠═a263a79c-9760-5590-b585-6ff4dabbc741
# ╟─11709c35-4584-5b12-ab52-339a2df1ff74
# ╠═d129d6aa-7f32-550a-bf26-bfbcfc4d34b9
# ╟─599c5018-aa7f-59b3-8dff-55984e5a513a
# ╠═ca97d702-39d2-5b6e-9f35-32a5ba5424a4
# ╟─8f177b7c-06cf-5027-a4d1-cb0fcd7bee04
# ╟─8aee3687-9aa4-537e-8c70-f6980d12070f
# ╠═eeb624a0-80df-5e1f-a8d5-0212954a5700
# ╠═6a0ec58a-d5f2-5d45-a01d-65d3d9c8e1ff
# ╠═7bda4d14-44b5-5888-a2df-b6c5cf3f1ab9
# ╟─81282bf7-2a5f-5725-b747-6a470bcc2b15
# ╠═786be66b-472b-54c9-8224-3253ce006e95
# ╠═8b45c4e3-b261-5451-97e0-3cdd3c6296de
# ╟─bbd53245-b328-5d38-8fe3-33c743f3aaa2
# ╠═da1a602e-d33e-5630-9adf-76089273bde2
# ╟─9d4897be-5aba-513e-bc7d-152d1eae7b69
# ╠═e62dab7d-7c06-571e-a163-8a6506599225
# ╟─b14a53f7-693e-52bb-a168-df1632389745
# ╠═f49cad31-0cc9-5e83-8780-ba8163fa1ef0
# ╟─08642690-03c0-5dd6-a614-2eaedfabf392
# ╠═30bd33d4-1d94-578a-a9e2-e3f0f2a01f87
# ╟─2f7d45d7-ca68-560d-b9b3-d5094de39387
# ╠═da260d09-c69f-5381-bf08-601388ce60ad
# ╟─020ffee1-6aaf-5ed5-a4f0-58363929757a
# ╠═118073b7-18be-555d-98c3-ed9455abc298
# ╟─1b4877bd-c64a-52ad-994a-e9ca44c44802
# ╠═43cace87-a7a5-5c64-8229-552f12dfb25a
# ╠═bb74a0d1-28c9-51d6-8247-289a44ffb8a5
# ╠═058fe6e8-1232-5a3e-a5d9-72025101a1c5
# ╟─e5b321d1-2d6c-5b67-a33d-10cf8e570c2e
# ╠═d9616c16-3029-580c-8380-75bf59b05196
# ╠═7627047e-485f-530f-b1ee-f6a9f12abb6c
# ╠═65980616-d6d6-5481-b82c-8c06cf2afc92
# ╟─33227c38-0d70-5de7-8467-38bf02dfa8e5
# ╠═21704637-968d-5d57-8ad2-a7f1c8d0536d
# ╠═659387d6-ba0d-5b15-8744-a212ec73376e
# ╟─d69eafc4-7a34-5ba4-bb3f-4cd5e9eebfd8
# ╠═8b74c9db-af12-5aab-8299-b5256b29b18d
# ╠═c0371d0c-8068-52c2-a9f3-b30423a2541f
# ╟─d2a41f5f-97b7-5b98-8a86-150a45bfd9fd
# ╟─817ef763-8223-55f7-ae18-97fe40b2845b
# ╠═bd6d6a10-5f25-5065-bcfa-b8c7a594378c
# ╠═a41cfc02-2c6d-505c-b9aa-d06017759817
# ╟─51ace113-a648-50fd-9dfe-8873987ff5b9
# ╠═8f3e1674-4b48-5f93-82c3-9e7d5a051034
# ╟─1107f45f-8f65-5976-b196-97dacea7b2d4
# ╠═263477f9-595f-5558-a917-f8c3d91b38e5
# ╠═5a642cd4-82d8-5d21-9cb6-e99e668780ae
# ╟─6709ddc0-03b9-56d3-9046-7df65f7790e8
# ╠═83ea30d3-e504-5427-b8f8-9cc9600563e5
# ╠═e5e7c762-0926-5683-b857-307168de6a1f
# ╟─3a823ff5-2034-5d50-8140-31d43ab97f1e
# ╠═a9606f3a-2efc-53b6-8b59-9442c9063f68
# ╠═3c274189-ce22-5104-be46-825bc5a2858c
# ╟─93fd3846-8d06-5188-995e-43f305947d20
# ╠═df07fa78-4895-5688-8467-83308cb35583
# ╠═39c23a65-9349-5fe5-9397-0f78b3c34e6d
# ╟─87fc6372-c1d3-5c8c-ae16-402579b7c43d
# ╠═6af67535-81ae-5e14-8c66-522def74f125
# ╟─dd203c1f-6e46-517b-bbe6-ee2f93fdf325
# ╠═1ebd9856-9824-57d4-b56b-5c340453bc56
# ╟─48284361-e75e-50cb-8b1d-37f3867789ca
# ╠═be59c0e0-74d2-55c8-a4a6-128800387a44
# ╠═c6e9495d-b1bb-5ffe-bd5d-89e937458a5a
# ╟─34d0cc77-ad8f-56c8-bb28-62ce48a4263d
# ╠═854656a1-31a5-59e9-ade5-f68eaf41375a
# ╠═f56276bb-cb1c-50a3-9230-29cffb1c3c33
# ╟─c30986cf-6147-571d-bf3f-3ce27b1f1144
# ╠═166ad4ad-3abe-5ea3-93f2-1c30a785c087
# ╟─e23ab1a7-b0ec-5cea-ab08-d8b14f179473
# ╠═ebf63df4-302a-5609-9349-e0d35df3f97a
# ╠═515cb308-f61a-5c8a-8238-1351eadcb43d
# ╟─e8650e00-004a-5d5d-a7c9-5e98976e212f
# ╠═ed0f336b-39cd-5824-ac54-1da718240562
# ╠═e0a4cc82-348a-556c-b629-853a53ae50a5
# ╟─c29bbd3c-e767-577e-8705-ea953fec27c3
# ╠═4be9215c-56a9-52b5-a15e-c354d5668546
# ╠═181118a2-a745-5903-899c-77268cee4452
# ╟─f4226c63-91bf-5b17-a526-0808803b530a
# ╠═8c305146-c129-5dc5-8453-2df6527d6cf7
# ╟─cdfd74be-a5fd-5210-a3be-7eb93bbd2c69
# ╠═859367e5-1a68-574d-ad6e-5981ae09676c
# ╟─7da4967b-00cd-5763-87a9-c4eebfc164f9
# ╠═8983a809-835f-55fd-b864-af4cbbd2f066
# ╟─4eb8252d-3505-542f-a3ff-4e5629bece5a
# ╟─f74439a1-b54b-56a8-b662-d9b0df3708c2
# ╠═a2d9d658-f141-5eb4-9cee-893df8ef38c9
# ╟─7c1093b1-9a0c-5bee-8721-9bce8a9b9641
# ╠═8fb68a7f-4a23-5393-b2f5-8b52a6934516
