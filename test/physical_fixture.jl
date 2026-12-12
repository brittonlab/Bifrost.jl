using Distributions, Random

# A deterministic distribution tests sample order without depending on RNG versions.
struct CyclicDraw <: ContinuousUnivariateDistribution
    values::Vector{Float64}
end
Random.rand(d::CyclicDraw, n::Int) = [d.values[mod1(i, length(d.values))] for i in 1:n]

function physical_draw(n = 4)
    group = ParticleGroup()
    newparticle!(group, "offset", CyclicDraw([1.3, -1.0, 0.2, -0.4]))
    return solve(group; nsamples = n)
end

function physical_model(value; connector = true, sinusoid = true, target = (12.0, 0.3, 0.2))
    path = PathModel()
    meta = [MetaAdd(:T_K, value), MetaAdd(:tension, 0.2 + value / 20)]
    straight!(path; length = 0.31 + value / 100, twist = 1.7, meta)
    bend!(path; radius = 0.071 + value / 1000, angle = π / 3, axis_angle = 0.43, meta)
    helix!(path; radius = 0.093, pitch = 0.021, turns = 0.37, axis_angle = 0.71, meta)
    rotator!(path, Canonical.rotator((1.0, 0.2, -0.3, 0.4)))
    straight!(path; length = 0.23, twist = -0.4, meta)
    connector && labframe!(path; point = target)
    spin = sinusoid ? (offset = 1.7 + value / 10, amplitude = 0.4 + value / 50,
                       wavenumber = 2.3 + value / 20, phase = 0.31 + value / 100) :
                      2.7 + value / 10
    xs = SMF28(ellipticity_axis_ratio = 1.02 + value / 1000,
               ellipticity_axis_angle = 0.37 + value / 100)
    FiberModel(path; cross_section = xs, T_ref_K = 250.0, spin)
end
