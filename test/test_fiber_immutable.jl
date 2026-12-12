module FiberImmutableTests

using Test, Bifrost
include(joinpath(@__DIR__, "physical_fixture.jl"))

# T-GUARDRAIL. `solve(problem)` shares a `Fiber` input with its solution instead of
# copying it, so a `Fiber` must not change after construction: neither through anything
# a caller can name nor through `solve` itself.

const _FI_λ = 1550e-9

# Every row type a fiber holds, each carrying meta, with an uncertain length and an
# uncertain rotator when `x` is `Particles`.
function _fi_model(x)
    path = PathModel()
    meta = [Nickname("row"), MetaAdd(:T_K, 2.0)]
    straight!(path; length = 0.3 + x / 100, twist = 1.1, meta)
    bend!(path; radius = 0.07, angle = π / 3, axis_angle = 0.4, meta)
    helix!(path; radius = 0.09, pitch = 0.02, turns = 0.4, meta)
    catenary!(path; a = 0.8, length = 0.5, meta)
    rotator!(path, Canonical.rotator((1.0, 0.2 + x / 10, -0.3, 0.4));
             meta = [Nickname("rotator")])
    jumpto!(path; point = (2.0, 0.5, 0.3), meta)
    labframe!(path)
    return FiberModel(path; cross_section = SMF28(ellipticity_axis_ratio = 1.02),
                      T_ref_K = 297.15, spin = 2.0)
end

_fi_scalar() = solve(_fi_model(0.0))
_fi_ensemble() = (draw = physical_draw(3); solve(_fi_model(draw[2]); uncertainty = draw[1]))

# Every mutable object reachable from `root` through what a caller can name: a field
# whose name has no leading underscore, an array or tuple element, and
# `scalarize(fiber, i)`. Returns access path => type, one entry per object.
#
# The walk does not enter a `ParticleGroupSolution`. A fiber holds its own copy of the
# draw record, and reads only its `identity` and `nsamples`, both immutable. Its
# `registrations` hold third-party distributions, which may be mutable and which no
# computation reads after the draw ("... hold their own draw record" pins both).
function _fi_reachable_mutables(root, label)
    found = Pair{String,Type}[]
    seen = IdDict{Any,Nothing}()
    stack = Any[(label, root)]
    while !isempty(stack)
        at, x = pop!(stack)
        (isbits(x) || x isa Union{String,Symbol,ParticleGroupSolution}) && continue
        if ismutable(x)
            haskey(seen, x) && continue
            seen[x] = nothing
            push!(found, at => typeof(x))
        end
        if x isa Union{AbstractArray,Tuple}
            for i in eachindex(x)
                push!(stack, ("$at[$i]", x[i]))
            end
            continue
        end
        sampled = x isa Fiber && particle_count(x) !== nothing
        if sampled
            for i in 1:particle_count(x)
                push!(stack, ("scalarize($at, $i)", scalarize(x, i)))
            end
        end
        for name in fieldnames(typeof(x))
            startswith(string(name), "_") && continue
            # A sampled fiber refuses these two; its samples carry them.
            sampled && name in (:path, :cross_section) && continue
            push!(stack, ("$at.$name", getfield(x, name)))
        end
    end
    return found
end

const _FI_COLUMNS = fieldnames(Bifrost.PathGeometry.Path)

# The reachable mutable objects by kind: a `Path` column, a segment's meta, a row table's
# vector, and anything else.
function _fi_kinds(found)
    meta = filter(p -> endswith(p.first, ".meta"), found)
    rows = filter(p -> !endswith(p.first, ".meta") && occursin(".rows", p.first), found)
    columns = filter(found) do p
        !endswith(p.first, ".meta") && !occursin(".rows", p.first) &&
            any(c -> endswith(p.first, ".path.$c"), _FI_COLUMNS)
    end
    other = setdiff(found, meta, rows, columns)
    return (; columns, meta, rows, other)
end

@testset "a fiber holds nothing a caller can mutate (T-GUARDRAIL)" begin
    # Catches a public field, or an element of one, that reaches a mutable container:
    # writing to it would change a fiber that solutions share. `other` fails closed on a
    # field added later.
    for (label, fiber) in (("scalar", _fi_scalar()), ("ensemble", _fi_ensemble()))
        kinds = _fi_kinds(_fi_reachable_mutables(fiber, "fiber"))
        @test isempty(kinds.columns)
        @test isempty(kinds.meta)
        @test isempty(kinds.rows)
        @test isempty(kinds.other)
    end
end

@testset "a fiber and its solutions hold their own draw record (T-GUARDRAIL)" begin
    # Catches a fiber or a solution holding the caller's draw record by reference: the
    # fixture's distribution holds a vector, so the caller's write below would reach it.
    group, x = physical_draw(3)
    values = group.registrations[1].distribution.values
    drawn = copy(values)
    fiber = solve(_fi_model(x); uncertainty = group)
    problem = PropagationProblem(fiber, _FI_λ; quantities = (:J,))
    solution = solve(problem)
    scalar = solve(PropagationProblem(_fi_scalar(), _FI_λ; quantities = (:J,));
                   uncertainty = group)
    values[1] = 99.0
    records = (fiber.uncertainty, scalarize(fiber, 2).uncertainty, solution.uncertainty,
               scalar.uncertainty)
    @test all(r -> r.identity == group.identity, records)
    @test all(r -> r.registrations[1].distribution.values == drawn, records)
    @test solution.uncertainty === fiber.uncertainty
    # The record is provenance: a write through the fiber's own copy changes no result.
    fiber.uncertainty.registrations[1].distribution.values[2] = -99.0
    again = solve(problem)
    @test all(i -> scalarize(again, i).J == scalarize(solution, i).J, 1:3)
end

# Whether `a` and `b` hold equal values in every field, internal ones included.
function _fi_same(a, b)
    typeof(a) === typeof(b) || return false
    a isa Union{Number,String,Symbol,Nothing} && return isequal(a, b)
    if a isa AbstractArray
        return size(a) == size(b) && all(i -> _fi_same(a[i], b[i]), eachindex(a))
    end
    return all(1:nfields(a)) do k
        isdefined(a, k) == isdefined(b, k) &&
            (!isdefined(a, k) || _fi_same(getfield(a, k), getfield(b, k)))
    end
end

@testset "solve leaves its input fiber unchanged (T-GUARDRAIL)" begin
    # Catches `solve` writing into a fiber it was given, such as a cache filled on first
    # use: solutions share their input fiber, so the write would reach every one of them.
    for fiber in (_fi_scalar(), _fi_ensemble())
        before = deepcopy(fiber)
        @test _fi_same(before, fiber)
        solve(PropagationProblem(fiber, _FI_λ; quantities = (:J, :J_dw, :dgd, :phase)))
        @test _fi_same(before, fiber)
    end
end

@testset "a fiber shares no vector its author holds (T-GUARDRAIL)" begin
    # Catches a read-only vector wrapped around a vector its author still holds, such as
    # the meta vector passed to `straight!` or a builder's own: `_ReadOnlyVector` does not
    # copy, so a write through the author's handle would reach the fiber.
    meta = AbstractMeta[Nickname("row"), MetaAdd(:T_K, 2.0)]
    pb = PathBuilder()
    straight!(pb; length = 0.3, twist = 1.1, meta)
    spin!(pb; rate = 2.0)
    bend!(pb; radius = 0.07, angle = π / 3, meta)
    rotator!(pb, Canonical.rotator((1.0, 0.2, -0.3, 0.4)); meta = meta[1:1])
    path = PathModel()
    straight!(path; length = 0.3, twist = 1.1, meta)
    bend!(path; radius = 0.07, angle = π / 3, meta)
    labframe!(path; point = (2.0, 0.5, 0.3))
    xs = SMF28(ellipticity_axis_ratio = 1.02)
    model = FiberModel(path; cross_section = xs, T_ref_K = 297.15)
    fibers = (Fiber(pb; cross_section = xs, T_ref_K = 297.15), solve(model))
    before = deepcopy(fibers)
    push!(meta, MetaAdd(:T_K, 50.0))
    meta[1] = Nickname("edited")
    for b in (pb, model.path)
        b.segments[1] = StraightSegment(9.0)
        push!(b.segments, StraightSegment(1.0))
        push!(b.spin_run, 2)
        b.spin_rates[end] = 5.0
    end
    @test _fi_same(before, fibers)
    # A segment constructed directly holds its own copy of the vector it was given.
    given = AbstractMeta[Nickname("direct")]
    segments = (StraightSegment(0.3; meta = given), RotatorSegment(Canonical.rotator(
        (1.0, 0.0, 0.0, 0.0)); meta = given))
    push!(given, MetaAdd(:T_K, 1.0))
    @test all(seg -> length(segment_meta(seg)) == 1, segments)
end

end # module
