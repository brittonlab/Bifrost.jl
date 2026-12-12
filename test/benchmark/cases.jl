# The case table: definitions only. `harness.jl` times them.
#
# Groups:
#   R route       the real fibre, scalar
#   L length      spun transit, steps-per-metre linearity
#   N particles   ensemble size × uncertainty kind: fixed and per-lane cost, and the long
#                 ensemble, whose lanes' breakpoints differ
#   W wavelengths 1 / 5 / 20 λ over 1500–1600 nm: per-λ cost
#   P threads     20 λ at 1–20 threads, or split across 2–20 processes: parallel
#                 efficiency, scalar (route_1km) and ensemble (100-particle sample)
#   A attribution four short fibres, which generator term costs what
#   X latency     `using Bifrost`, fixture setup and first solve in fresh processes
#   T target      the target workload, route_10km × 100 particles × 20 λ
#
# Tiers: `quick` runs `:quick`; `full` adds `:full`; `target` runs `:target`.

include(joinpath(@__DIR__, "fixtures.jl"))

using Bifrost.PathIntegral: SolverParams, PropagatorStats
using Bifrost.PathGeometry: path_length

const ROUTE_RTOL = 1e-9                  # the library default, `SolverParams().rtol`

"""
    BenchCase

One timed configuration. `setup()` returns the object to solve (untimed);
`solve(obj)` runs it and returns `(; J, accepted, rejected)`, where `J` holds one
Jones matrix per wavelength. `warmup()`, when given, compiles the same methods
on a cheaper fibre so a long case is timed once rather than run twice.

A case with `procs = k` splits `lambdas` into `k` contiguous chunks, each solved by
`solve_at(obj, λs)` in its own single-thread process, all started together.
"""
Base.@kwdef struct BenchCase
    name::String
    realize::Union{Nothing,Function} = nothing
    solve_retained::Union{Nothing,Function} = nothing
    solve_retained_at::Union{Nothing,Function} = nothing
    group::Symbol
    tier::Symbol
    mode::Symbol                     # :jones (J only) or :sensitivity (J and G)
    n_particles::Int = 0             # 0 for a scalar solve
    n_lambda::Int = 1
    rtol::Float64 = ROUTE_RTOL
    threads::Int = 0                 # 0: this process; k: a subprocess with `-t k`
    procs::Int = 0                   # 0: one process; k: `lambdas` split over k processes
    length_m::Function
    setup::Function
    solve::Function
    lambdas::Vector{Float64} = Float64[]
    solve_at::Union{Nothing,Function} = nothing
    warmup::Union{Nothing,Function} = nothing
end

const LATENCY_CASES = ("X.using", "X.fixture_setup", "X.first_solve")

# One roster for the public physical solve workflow.
function bench_specs()
    specs = NamedTuple[]
    function add(name, group, tier; mode = :jones, n_particles = 0, n_lambda = 1,
                 threads = 0, procs = 0)
        push!(specs, (; name, group, tier, mode, n_particles, n_lambda,
                      threads, procs, rtol = ROUTE_RTOL))
    end
    for name in ("straight", "bend", "helix", "manyseg")
        add("A.$name", :A, :quick; mode = :sensitivity)
    end
    add("L.transit105m", :L, :quick)
    add("L.transit1050m", :L, :full)
    add("R.route1km.J", :R, :quick)
    add("R.route1km.sens", :R, :full; mode = :sensitivity)
    add("R.route10km.J", :R, :full)
    add("N.sample.thermal.n100.sens", :N, :full; mode = :sensitivity, n_particles = 100)
    for kind in (:thermal, :radius)
        add("N.sample.$kind.n100", :N, :quick; n_particles = 100)
        for n in (1, 10, 100)
            add("N.route1km.$kind.n$n", :N, :full; n_particles = n)
        end
    end
    for n in (1, 10, 100)
        add("N.long.shift.n$n", :N, n == 100 ? :full : :quick; mode = :sensitivity,
            n_particles = n)
    end
    for n in (1, 5, 20)
        add("W.route1km.l$n", :W, :full; n_lambda = n)
    end
    for t in (1, 2, 4, 10, 20)
        add("P.route1km.l20.t$t", :P, :full; n_lambda = 20, threads = t)
        add("P.sample.n100.l20.t$t", :P, :full;
            n_particles = 100, n_lambda = 20, threads = t)
    end
    for k in (2, 4, 10, 20)
        add("P.route1km.l20.p$k", :P, :full; n_lambda = 20, procs = k)
        add("P.sample.n100.l20.p$k", :P, :full;
            n_particles = 100, n_lambda = 20, procs = k)
    end
    for kind in (:thermal, :radius)
        name = "T.route10km.$kind.n100.l20"
        add("$name.p20", :T, :target; n_particles = 100, n_lambda = 20, procs = 20)
        add(name, :T, :target; n_particles = 100, n_lambda = 20)
    end
    return specs
end

include("physical_cases.jl")

bench_cases() = physical_case.(bench_specs())
