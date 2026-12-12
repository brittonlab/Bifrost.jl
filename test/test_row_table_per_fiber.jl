module RowTablePerFiberTests

using Test, Bifrost
include(joinpath(@__DIR__, "physical_fixture.jl"))

# T-GUARDRAIL. A realized `Fiber` carries one `_RowTable`, and every generator closure
# captures that table instead of building its own. The counts are exact: object identity of
# the captured table, and bytes allocated by building a closure against the bytes of the
# table, which one rebuild would cost.

const _RT_λ = 1550e-9
const _RT_XS = SMF28(ellipticity_axis_ratio = 1.03)

function _rt_fiber()
    path = PathModel()
    for k in 1:30
        straight!(path; length = 0.2 + 0.01k, twist = k % 2 == 0 ? 1.5 : 0.0)
        bend!(path; radius = 0.06, angle = π / 6, axis_angle = 0.3)
        rotator!(path, Canonical.rotator((cos(0.1k), sin(0.1k), 0.0, 0.0)))
    end
    labframe!(path)
    return solve(FiberModel(path; cross_section = _RT_XS, T_ref_K = 297.15))
end

# The captured table of a closure, found by type: closures hold it as one field.
function _rt_captured_tables(closure)
    return [getfield(closure, n) for n in fieldnames(typeof(closure))
            if getfield(closure, n) isa Bifrost.PathGeometry._RowTable]
end

@testset "one row table per Fiber (T-GUARDRAIL)" begin
    fiber = _rt_fiber()
    rows = getfield(fiber, :_rows)
    @test rows isa Bifrost.PathGeometry._RowTable
    @test length(rows.kind) == length(fiber.path.seg)

    closures = (Bifrost.generator_K(fiber, _RT_λ), Bifrost.generator_Kω(fiber, _RT_λ),
                Bifrost.FiberPath._generator_K_material(fiber, _RT_λ),
                Bifrost.FiberPath._generator_Kω_material(fiber, _RT_λ),
                Bifrost.FiberPath._material_frame(fiber),
                Bifrost.FiberPath._material_periods(fiber))
    for closure in closures
        tables = _rt_captured_tables(closure)
        @test length(tables) == 1
        @test all(t -> t === rows, tables)
    end

    # Building a closure allocates less than building one table: no rebuild.
    table_bytes = @allocated Bifrost.PathGeometry._RowTable(fiber.path)
    for build in (() -> Bifrost.generator_K(fiber, _RT_λ),
                  () -> Bifrost.generator_Kω(fiber, _RT_λ),
                  () -> Bifrost.FiberPath._material_frame(fiber),
                  () -> Bifrost.FiberPath._material_periods(fiber))
        build()
        @test (@allocated build()) < table_bytes
    end

    # The table follows the realization: scalar copies, samples and a nominal share it.
    draw, value = physical_draw(3)
    sampled = solve(physical_model(value); uncertainty = draw)
    nominal = getfield(sampled, :_nominal)
    @test getfield(sampled, :_rows) === getfield(nominal, :_rows)
    for s in getfield(sampled, :_samples)
        @test getfield(s, :_rows) isa Bifrost.PathGeometry._RowTable
    end

    # The lane closures read each lane's own table.
    lanes = getfield(sampled, :_samples)
    for closure in (Bifrost.FiberPath._material_frame_lanes(lanes, nominal),
                    Bifrost.FiberPath._material_periods_lanes(lanes, nominal))
        tables = getfield(closure, :lane_rows)
        @test length(tables) == length(lanes)
        @test all(j -> tables[j] === getfield(lanes[j], :_rows), eachindex(lanes))
    end
end

# T-GUARDRAIL. Every vector reachable from a realized fiber is sized exactly. A vector
# grown by `push!` keeps the unused capacity of its last growth, which a realized fiber
# retains and every deep copy repeats. The count is exact, in elements.

# The capacity of a vector, the length of its backing `Memory`.
_rt_capacity(v::Vector) = length(v.ref.mem)

# Only the containers that own their elements, `Array` and `Memory`, are walked by
# element. Any other object, a wrapping array type included, is walked by its fields, so
# the vector inside a wrapper is reached and counted.
function _rt_unused_capacity(x, seen = IdDict{Any,Nothing}())
    (isbits(x) || x isa Union{Module,DataType,Function,Symbol,String} ||
     haskey(seen, x)) && return 0
    seen[x] = nothing
    n = x isa Vector ? _rt_capacity(x) - length(x) : 0
    if x isa Union{Array,Memory}
        for i in eachindex(x)
            isassigned(x, i) && (n += _rt_unused_capacity(x[i], seen))
        end
    else
        for f in fieldnames(typeof(x))
            isdefined(x, f) && (n += _rt_unused_capacity(getfield(x, f), seen))
        end
    end
    return n
end

# A vector type that wraps a `Vector`, as a read-only view does. The walk must reach the
# wrapped vector; walked by element instead, a wrapper would hide its capacity.
struct _RtWrapped{T} <: AbstractVector{T}
    data::Vector{T}
end
Base.size(w::_RtWrapped) = size(w.data)
Base.getindex(w::_RtWrapped, i::Int) = w.data[i]

@testset "a realized fiber retains no unused capacity (T-GUARDRAIL)" begin
    grown = Float64[]
    for k in 1:5
        push!(grown, k)
    end
    unused = _rt_capacity(grown) - length(grown)
    @test unused > 0                   # guard: `push!` left capacity to detect
    @test _rt_unused_capacity(_RtWrapped(grown)) == unused

    fiber = _rt_fiber()
    connector = only(ps.segment for ps in fiber.path.seg
                     if ps.segment isa Bifrost.PathGeometry._ArcConnector)
    @test _rt_unused_capacity(connector.rows) == 0     # the inner path's table
    @test _rt_unused_capacity(fiber) == 0
    # A sinusoidal spin adds feature positions to each row's `_features` vector.
    draw, value = physical_draw(3)
    @test _rt_unused_capacity(solve(physical_model(value); uncertainty = draw)) == 0
end

# T-GUARDRAIL. Realizing a model builds one row table per realized fiber: the fiber that
# reads the built path reuses the table of the one that bound it, and the path that
# resolves an omitted lab endpoint is built without being bound. The counter also counts
# the table of every arc connector's inner path, one per connector build, so each count
# below is written as fibers plus connector builds.
const _RT_BUILDS = Bifrost.PathGeometry._ROW_TABLE_BUILDS

function _rt_builds(f)
    f()
    _RT_BUILDS[] = 0
    f()
    return _RT_BUILDS[]
end

function _rt_model(point)
    path = PathModel()
    straight!(path; length = 0.5)
    rotator!(path, Canonical.rotator((0.5, 0.5, 0.5, 0.5)))
    bend!(path; radius = 0.3, angle = 0.5, axis_angle = 0.3)
    point === nothing ? labframe!(path) : labframe!(path; point)
    return FiberModel(path; cross_section = _RT_XS, T_ref_K = 297.15)
end

@testset "a solve builds one row table per realized fiber (T-GUARDRAIL)" begin
    # One fiber and one lab connector.
    for point in (nothing, (1.0, 2.0, 3.0))
        model = _rt_model(point)
        @test _rt_builds(() -> Fiber(model)) == 1 + 1
        @test _rt_builds(() -> solve(model)) == 1 + 1
        @test _rt_builds(() -> solve(PropagationProblem(model, _RT_λ;
                                                        quantities = (:J,)))) == 1 + 1
    end
    # A sampled solve realizes the nominal and each of its three lanes. Their `:T_K` and
    # `:tension` meta build each lane's connector twice: once in the unstrained build that
    # sets its length, once in the fiber.
    draw, value = physical_draw(3)
    @test _rt_builds(() -> solve(physical_model(value); uncertainty = draw)) == 4 * (1 + 2)
end

# A `jumpto!` before the lab connector: its arc connector's inner path counts once per
# build that places it, so the counter sees the rows before the lab connector built twice.
function _rt_jump_model(point; strained = false, ratio = 1.03)
    meta = strained ? [MetaAdd(:T_K, 20.0)] : AbstractMeta[]
    path = PathModel()
    straight!(path; length = 0.5, meta)
    jumpto!(path; point = (1.9, 0.6, 0.4), incoming_tangent = (0.0, 1.0, 0.0))
    bend!(path; radius = 0.3, angle = 0.5, axis_angle = 0.3, meta)
    point === nothing ? labframe!(path) : labframe!(path; point)
    return FiberModel(path; cross_section = SMF28(ellipticity_axis_ratio = ratio),
                      T_ref_K = 297.15)
end

@testset "a sampled solve reads an omitted lab point once (T-GUARDRAIL)" begin
    # Catches the rows before an omitted lab point built again for each realization. A
    # realization is its fiber and two connectors, each built once, or twice under strain,
    # whose unstrained build sets connector lengths. An omitted point adds one build of
    # the nominal's rows before the lab connector, which are not bound.
    draw, value = physical_draw(3)
    for strained in (false, true), point in (nothing, (1.0, 2.0, 3.0))
        builds = strained ? 2 : 1
        model = _rt_jump_model(point; strained, ratio = 1.03 + value / 1000)
        @test _rt_builds(() -> solve(model; uncertainty = draw)) ==
              4 * (1 + 2 * builds) + (point === nothing ? builds : 0)
    end
end

@testset "a scalar solve with an omitted lab point builds once (T-GUARDRAIL)" begin
    # Catches the rows before an omitted lab point built apart from the fiber that places
    # them: the count then exceeds that of the same model given a point.
    for strained in (false, true), point in (nothing, (1.0, 2.0, 3.0))
        builds = strained ? 2 : 1
        model = _rt_jump_model(point; strained)
        @test _rt_builds(() -> solve(model)) == 1 + 2 * builds
    end
end

end
