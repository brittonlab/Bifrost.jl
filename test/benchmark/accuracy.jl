# Convergence audits against tighter scalar solves of retained physical samples.
using Bifrost.FiberPath: scalarize

const ACC_REFERENCE_RTOL = 1e-11
const ACC_LAMBDAS = (1500e-9, 1550e-9, 1600e-9)

"Worst-case angle (degrees) on the Poincaré sphere between the outputs of `J` and `Jref`."
function sop_error_deg(J, Jref)
    U = Jref' * J
    _, θ = mueller_to_axis_angle(mueller(JonesMatrix(U)))
    return rad2deg(θ)
end


# Audit the actual retained lanes against tighter scalar solves, with their own
# physical endpoints. This measures convergence, not independent physics accuracy.
function physical_audit(fixture, Js, λs; Gs = nothing, dgds = nothing)
    fiber = physical_realize(fixture)
    n = particle_count(fiber)
    indices = n === nothing ? [1] : sort(unique(vcat([
        sortperm(values)[[1, cld(length(values), 2), length(values)]]
        for values in values(fixture.values)]...)))
    rows = Dict{String,Any}[]
    for c in unique([1, cld(length(λs), 2), length(λs)]), i in indices
        f = n === nothing ? fiber : scalarize(fiber, i)
        actual = n === nothing ? Js[c] : Bifrost.PathIntegral._sample_matrix(Js[c], i)
        fixed = Bifrost.PathIntegral._fixed_budget_run(f, λs[c], true,
            SolverParams(rtol = ACC_REFERENCE_RTOL, atol = 1e-14))
        a = Bifrost.PathIntegral._endpoint_record(f, f.s_start)
        b = Bifrost.PathIntegral._endpoint_record(f, f.s_end)
        reference = Bifrost.PathIntegral._lab_matrix(fixed.J, a, b)
        e = sop_error_deg(actual, reference)
        row = Dict{String,Any}("lane" => i, "lambda_m" => λs[c], "sop_error_deg" => e,
                         "budget_deg" => rad2deg(PHYSICAL_BUDGETS.J),
                         "length_m" => f.s_end - f.s_start,
                         "reference_rtol" => ACC_REFERENCE_RTOL, "reference_atol" => 1e-14)
        if Gs !== nothing
            G = n === nothing ? Gs[c] : Bifrost.PathIntegral._sample_matrix(Gs[c], i)
            Gref = Bifrost.PathIntegral._lab_matrix(fixed.J_dw, a, b)
            row["J_dw_error_s"] = sqrt(sum(abs2, G - Gref))
            actual_dgd = n === nothing ? dgds[c] : dgds[c].particles[i]
            row["dgd_error_s"] = abs(actual_dgd - dgd(reference, Gref))
            row["J_dw_budget_s"] = PHYSICAL_BUDGETS.J_dw
            row["dgd_budget_s"] = PHYSICAL_BUDGETS.J_dw
        end
        push!(rows, row)
        @printf("physical lane %3d λ=%7.2f nm: %.3e° / %.3e°\n", i, λs[c] * 1e9,
                e, rad2deg(PHYSICAL_BUDGETS.J))
    end
    return rows
end

function physical_accuracy(depth)
    cases = bench_cases()
    names = depth == "full" ?
        ("R.route1km.J", "R.route1km.sens", "N.sample.thermal.n100.sens", "R.route10km.J", "N.route1km.thermal.n100",
         "N.route1km.radius.n100", "T.route10km.thermal.n100.l20",
         "T.route10km.radius.n100.l20") :
        ("A.bend", "R.route1km.J", "N.sample.thermal.n100", "N.sample.radius.n100")
    rows = Dict{String,Any}[]
    for name in names
        case = only(filter(c -> c.name == name, cases))
        fixture = case.setup()
        λs = collect(ACC_LAMBDAS)
        output = case.solve_at(fixture, λs)
        audit = physical_audit(fixture, output.J, λs; Gs = output.J_dw, dgds = output.dgd)
        foreach(r -> r["name"] = name, audit)
        append!(rows, audit)
    end
    return rows
end
