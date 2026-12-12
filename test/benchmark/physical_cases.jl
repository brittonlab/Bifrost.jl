# Physical models, recorded ParticleGroup draws and public budgeted propagation.
using Random
using Distributions: truncated
using LinearAlgebra

const PHYSICAL_BUDGETS = OutputBudgets(J = deg2rad(0.25), J_dw = 0.1e-15)
const PHYSICAL_SEED = Bifrost.TEST_SEED

control_record(params) = Dict(string(name) => something(getfield(params, name),
    "interval-default") for name in fieldnames(typeof(params)))

function physical_inputs(kind, n)
    n == 0 && return (; draw = nothing, seg = AbstractMeta[], spools =
                        [AbstractMeta[] for _ in 1:3], values = Dict{String,Any}())
    Random.seed!(PHYSICAL_SEED)
    group = ParticleGroup()
    if kind == :thermal
        newparticle!(group, "temperature_shift_K",
            truncated(Normal(0.0, THERMAL_SIGMA_K), 200.0 - 297.15, 300.0 - 297.15))
        draw, shift = solve(group; nsamples = n)
        return (; draw, seg = [MetaAdd(:T_K, shift)],
                 spools = [AbstractMeta[] for _ in 1:3],
                 values = Dict{String,Any}("temperature_shift_K" => copy(shift.particles)))
    end
    for k in 1:3
        newparticle!(group, "spool$(k)_radius_scale",
            truncated(Normal(1.0, SPOOL_RADIUS_SIGMA_REL), 0.97, 1.03))
    end
    draw, scales... = solve(group; nsamples = n)
    R, h = SPOOL_RADIUS_M, SPOOL_PITCH_M / 2π
    spools = [[MetaMul(:radius, scale),
               MetaMul(:turns, sqrt(R^2 + h^2) / sqrt((scale * R)^2 + h^2))]
              for scale in scales]
    values = Dict{String,Any}("spool$(k)_radius_scale" => copy(scales[k].particles)
                              for k in eachindex(scales))
    return (; draw, seg = AbstractMeta[], spools, values)
end

# The long ensemble: about 23 m of 44 rows of every segment kind, two rotators, a connector, a
# sinusoidal material spin, and one drawn shift moving temperature, tension, lengths,
# radii, spin, and core ellipticity at once, so the lanes' breakpoints differ. Lengths and
# radii in m, twist and spin in rad/m, T_K in K from T_ref_K, tension in N.
include(joinpath(@__DIR__, "..", "physical_fixture.jl"))      # CyclicDraw

function long_draw(n)
    group = ParticleGroup()
    newparticle!(group, "shift", CyclicDraw([1.3 * sin(2.1 * i + 0.3) for i in 1:n]))
    return solve(group; nsamples = n)
end

function long_model(value)
    path = PathModel()
    meta = [MetaAdd(:T_K, value), MetaAdd(:tension, 0.2 + value / 20)]
    for k in 1:8
        straight!(path; length = 0.4 + 0.05k + value / 100, twist = 1.1 - 0.2k, meta)
        bend!(path; radius = 0.06 + 0.004k + value / 1000, angle = π / 4 + 0.05k,
              axis_angle = 0.3k, meta)
        helix!(path; radius = 0.09 + 0.002k, pitch = 0.02, turns = 0.6 + 0.1k,
               axis_angle = 0.5 + 0.2k, meta)
        straight!(path; length = 0.25, meta)
        bend!(path; radius = 0.11, angle = π / 5, axis_angle = -0.4k, meta)
        k in (3, 6) && rotator!(path, Canonical.rotator((1.0, 0.1k, -0.3, 0.2)))
    end
    straight!(path; length = 0.3, twist = 0.5, meta)
    labframe!(path; point = (14.0, 2.0, -0.5))
    spin = (offset = 1.7 + value / 10, amplitude = 0.4 + value / 50,
            wavenumber = 2.3 + value / 20, phase = 0.31 + value / 100)
    xs = SMF28(ellipticity_axis_ratio = 1.02 + value / 1000,
               ellipticity_axis_angle = 0.37 + value / 100)
    FiberModel(path; cross_section = xs, T_ref_K = 250.0, spin)
end

function physical_fixture(case; warm = false)
    if occursin(".long.", case.name) && !warm
        draw, shift = long_draw(case.n_particles)
        values = Dict{String,Any}("shift" => copy(shift.particles))
        return (; model = long_model(shift), draw, values)
    end
    kind = occursin("radius", case.name) ? :radius : :thermal
    inputs = physical_inputs(kind, case.n_particles)
    path = PathModel()
    xs, spin = ROUTE_CROSS_SECTION, ROUTE_SPIN_RATE
    if case.group == :A
        xs = SMF28()
        spin = 0.0
        if case.name == "A.straight"
            straight!(path; length = 1.0)
        elseif case.name == "A.bend"
            straight!(path; length = 0.5)
            bend!(path; radius = 0.08, angle = π / 2)
            straight!(path; length = 0.5)
        elseif case.name == "A.helix"
            xs, spin = SMF28(ellipticity_axis_ratio = 1.05), 3.0
            straight!(path; length = 0.5)
            # -π/2 keeps the orientation the step baseline was recorded on, as in `spool!`.
            helix!(path; radius = 0.08, pitch = 0.01, turns = 4, axis_angle = -π / 2)
            straight!(path; length = 0.5)
        else
            xs, spin = SMF28(ellipticity_axis_ratio = 1.05), 3.0
            for i in 1:20
                straight!(path; length = 0.02)
                bend!(path; radius = 0.05, angle = π / 6, axis_angle = 2π * i / 20)
            end
        end
    elseif warm || occursin("sample", case.name)
        route_sample_builder(; path, seg = inputs.seg, spool_extra = inputs.spools[1],
                              scale = warm ? 0.01 : 1.0)
    elseif case.group == :L
        transit_builder(occursin("1050m", case.name) ? 10 : 1; path)
    else
        route_builder(occursin("10km", case.name) ? :km10 : :km1; path,
                      seg = inputs.seg, spool = k -> vcat(inputs.seg, inputs.spools[k]))
    end
    labframe!(path)
    model = FiberModel(path; cross_section = xs, T_ref_K = 297.15, spin)
    return (; model, inputs.draw, inputs.values)
end

physical_realize(fixture) = solve(fixture.model; uncertainty = fixture.draw)

function physical_outputs(fiber, λs, sensitivity)
    quantities = sensitivity ? (:J, :J_dw, :dgd) : (:J,)
    # Spawn explicitly; fetch in wavelength order, never completion order.
    tasks = [Threads.@spawn solve(PropagationProblem(fiber, λ; quantities);
                                  budgets = PHYSICAL_BUDGETS) for λ in λs]
    solutions = fetch.(tasks)
    runs = [Dict("lambda_m" => λs[i], "rtol" => run.params.rtol,
                 "atol" => run.params.atol, "controls" => control_record(run.params),
                 "accepted" => sum(s.accepted_steps for s in run.intervals),
                 "rejected" => sum(s.rejected_steps for s in run.intervals))
            for i in eachindex(λs) for run in solutions[i].stats]
    errors = [Dict("lambda_m" => s.lambda_m, "J_rad" => maximum(s.error_estimates.J),
                    "J_dw_s" => sensitivity ? maximum(s.error_estimates.J_dw) : 0.0,
                    "dgd_s" => sensitivity ? maximum(s.error_estimates.dgd) : 0.0)
              for s in solutions]
    return (; J = [s.J for s in solutions],
            J_dw = sensitivity ? [s.J_dw for s in solutions] : nothing,
            dgd = sensitivity ? [s.dgd for s in solutions] : nothing,
            accepted = sum(r["accepted"] for r in runs),
            rejected = sum(r["rejected"] for r in runs), runs, errors)
end

function physical_case(original)
    fixture = physical_fixture(original)
    λs = wavelengths(original.n_lambda)
    sensitivity = original.mode == :sensitivity
    retained_at = (f, wavelengths) -> physical_outputs(f, wavelengths, sensitivity)
    retained = f -> retained_at(f, λs)
    solve_at = (obj, wavelengths) ->
        physical_outputs(physical_realize(obj), wavelengths, sensitivity)
    nominal = Bifrost.FiberPath._group_project_model(fixture.model, fixture.draw, 0)
    length_m = arc_length(Fiber(nominal).path)
    return BenchCase(; original.name, original.group, original.tier, original.mode,
        original.n_particles, original.n_lambda, original.rtol, original.threads,
        original.procs, length_m = () -> length_m, setup = () -> fixture,
        realize = physical_realize, solve_retained = retained, solve_retained_at = retained_at,
        solve = obj -> solve_at(obj, λs), lambdas = λs, solve_at,
        warmup = () -> solve_at(physical_fixture(original; warm = true), λs[1:1]))
end
