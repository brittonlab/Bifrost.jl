# Physical problems for the numerical drift checks, in the present-day API.
#
# This catalog may grow and follow the API, but every problem recorded by a
# capture_NN.jl must still build the SAME physical fiber as that capture's frozen
# historical version: same geometry, inputs, cross section and lab output port.
# Closed bends and closed helices restore the +x tangent, so the terminal lab
# connector is the same physical straight in every API that captured them.
# DRIFT_AUTHORIZED_FAILURES lists the exceptions.
using Test
using Bifrost
using Bifrost.PolarizationMath.Canonical: rotator

const DRIFT_OUTPUT_POINT = (12.0, 0.0, 0.0)

# Problems whose rows a capture is authorized to fail, by a decision of the repository
# owner: the fiber that capture recorded can no longer be built, or the model it was
# recorded under has changed, and a later capture records the problem as it is built
# today. Nothing else in that capture may fail.
const DRIFT_AUTHORIZED_FAILURES = Dict{String,Tuple{Vararg{String}}}()

# The testset of a row that its capture is authorized to fail. The row runs like any
# other. It reports one broken result while any of its checks fails, and a failure once
# they all pass, so an authorization that no longer applies cannot stay.
mutable struct AuthorizedDriftFailure <: Test.AbstractTestSet
    description::String
    failed::Int
    AuthorizedDriftFailure(description; kwargs...) = new(description, 0)
end
Test.record(ts::AuthorizedDriftFailure, ::Test.Pass) = ts
Test.record(ts::AuthorizedDriftFailure, ::Union{Test.Fail,Test.Error}) =
    (ts.failed += 1; ts)
function Test.finish(ts::AuthorizedDriftFailure)
    authorized_failure_still_fails = ts.failed > 0
    if authorized_failure_still_fails
        Test.record(Test.get_testset(), Test.Broken(:test, ts.description))
    else
        @test authorized_failure_still_fails
    end
    return ts
end

"""
    drift_problem(name::Symbol, value) -> FiberModel

Return problem `name` at parameter `value` as a present-day `FiberModel`. Throws an
`ArgumentError` for a name this catalog does not define.
"""
function drift_problem(name::Symbol, value)
    name in (:straight, :bend, :helix, :constant_spin, :sinusoidal_spin, :rotators,
             :thermal_strain) || throw(ArgumentError("unknown drift problem :$name"))
    spin = name == :constant_spin ? 2.7 + value / 10 :
        name == :sinusoidal_spin ?
            (offset = 1.7, amplitude = 0.4 + value / 50, wavenumber = 2.3, phase = 0.31) :
            0.0
    meta = name == :thermal_strain ?
        [MetaAdd(:T_K, value), MetaAdd(:tension, 0.2 + value / 20)] : AbstractMeta[]
    path = PathModel()
    straight!(path; length = 0.31 + value / 100, twist = 0.7, meta)
    if name in (:bend, :constant_spin, :sinusoidal_spin, :thermal_strain)
        bend!(path; radius = 0.071 + value / 1000, angle = 2π, axis_angle = 0.43, meta)
        bend!(path; radius = 0.093, angle = 2π, axis_angle = 1.17, meta)
    elseif name == :helix
        helix!(path; radius = 0.081, pitch = 0.0, turns = 2.0, axis_angle = -π / 2, meta)
    elseif name == :rotators
        rotator!(path, rotator((1.0, 0.2, -0.3, 0.4)))
    end
    straight!(path; length = 0.23, twist = -0.4, meta)
    labframe!(path; point = DRIFT_OUTPUT_POINT)
    xs = SMF28(ellipticity_axis_ratio = 1.02 + value / 1000, ellipticity_axis_angle = 0.37)
    return FiberModel(path; cross_section = xs, T_ref_K = 250.0, spin)
end

# Lab-basis conversion written out here, independently of Bifrost's internal
# _lab_matrix, so the endpoint conversion is itself under test.
function drift_lab_basis(f, s)
    frame = bishop_frame(f.path, s)
    return [frame.bishop_e1[2] frame.bishop_e2[2];
            frame.bishop_e1[3] frame.bishop_e2[3]]
end
drift_lab(f, J) = drift_lab_basis(f, f.s_end) * J * drift_lab_basis(f, f.s_start)'
