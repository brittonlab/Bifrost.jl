using Test
using Bifrost
import CommonSolve

const UT = Bifrost.Utils

@testset "Shared solve binding (T-GUARDRAIL)" begin
    @test Bifrost.solve === CommonSolve.solve
    @test :solve in names(Bifrost)
end

@testset "Validity range primitives" begin
    # T-GUARDRAIL: a range checks one value, returning it in range and throwing outside.
    r = ValidRange(1.0, 2.0, "demo")
    @test UT._check_range(1.5, r) == 1.5
    @test UT._check_range(1.0, r) == 1.0      # closed lower bound
    @test UT._check_range(2.0, r) == 2.0      # closed upper bound
    @test_throws ArgumentError UT._check_range(0.999, r)
    @test_throws ArgumentError UT._check_range(2.001, r)
    @test_throws ArgumentError UT._check_range(NaN, r)
    @test_throws ArgumentError UT._check_range(Inf, r)

    # T-GUARDRAIL: the NamedTuple method validates each value against its keyed range.
    ranges = (a = ValidRange(0.0, 1.0, "a"), b = ValidRange(10.0, 20.0, "b"))
    @test UT._check_range((a = 0.5, b = 15.0), ranges) === nothing
    @test_throws ArgumentError UT._check_range((a = 0.5, b = 25.0), ranges)
end

@testset "UnsupportedPropertyError" begin
    # T-GUARDRAIL: the exception carries the property/owner pair and renders both
    # in its message, independent of any material-layer caller.
    e = UnsupportedPropertyError("n_2", "demo-component")
    msg = sprint(showerror, e)
    @test occursin("n_2", msg)
    @test occursin("demo-component", msg)
end

@testset "read-only vector (T-GUARDRAIL)" begin
    # Catches a write that reaches the wrapped vector, and a read that differs from it.
    data = [0.5, -1.0, 2.0]
    v = Bifrost._ReadOnlyVector(copy(data))
    @test v == data && collect(v) == data && v[end] == 2.0 && @inbounds(v[2]) == -1.0
    @test !ismutable(v)
    for write! in (v -> v[1] = 0.0, v -> v .= 0.0, v -> fill!(v, 0.0), sort!,
                   v -> view(v, 1:2)[1] = 0.0, v -> copyto!(v, [9.0]))
        @test_throws PathReadOnlyError write!(v)
    end
    # The refusal names the domain object, the index written and what to do instead.
    err = try v[2] = 0.0 catch e e end
    @test err == PathReadOnlyError(2)
    @test occursin("read-only", sprint(showerror, err)) &&
          occursin("PathModel", sprint(showerror, err))
    for grow! in (v -> push!(v, 1.0), v -> append!(v, [1.0]), v -> resize!(v, 0), empty!,
                  v -> deleteat!(v, 1), v -> insert!(v, 1, 0.0), pop!)
        @test_throws MethodError grow!(v)
    end
    @test v == data
    for derived in (copy(v), v[1:2], map(identity, v), v .+ 0.0)
        @test derived isa Vector{Float64}
    end
    # A deep copy holds its own data, as the copy of a FiberModel input must.
    copied = deepcopy(v)
    @test copied isa Bifrost._ReadOnlyVector{Float64} && copied == data
    @test copied._data !== v._data
end
