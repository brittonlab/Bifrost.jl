using Test
using Bifrost
using MonteCarloMeasurements: Particles, StaticParticles
using StaticArrays: SVector, SMatrix
using Distributions: Uniform

# T-GUARDRAIL: the walk that locates `Particles` in a model reports each site under a
# fixed label. A caller reads the labels in error messages, so the exact strings are the
# contract. The expected strings are written out, not computed by the walk.

const _PS = Bifrost.FiberPath
_ps_P(a, b) = Particles([a, b])

# Deliberately awkward: meta payloads on a straight and a bend, a rotator's complex Jones
# matrix, a twist, a sinusoidal spin and an uncertain cross section, beside scalar rows.
function _ps_model()
    path = PathModel()
    straight!(path; length = 1.0,
              meta = [MetaAdd(:T_K, _ps_P(1.0, 2.0)), MetaAdd(:tension, 0.0)])
    bend!(path; radius = _ps_P(0.3, 0.31), angle = π / 2, axis_angle = 0.2,
          meta = [MetaMul(:length, _ps_P(1.0, 1.01))])
    a = complex(_ps_P(0.6, 0.7), 0.0)
    rotator!(path, JonesMatrix([a 0; 0 conj(a)]))
    straight!(path; length = 0.5, twist = _ps_P(0.1, 0.2))
    labframe!(path)
    return FiberModel(path; cross_section = SMF28(ellipticity_axis_ratio = _ps_P(1.03, 1.04)),
                      T_ref_K = 297.15,
                      spin = (offset = _ps_P(0.5, 0.6), amplitude = 0.1, wavenumber = 3.0,
                              phase = _ps_P(0.0, 0.1)))
end

@testset "particle-site labels are fixed (T-GUARDRAIL)" begin
    sites = _PS._model_particle_sites(_ps_model())
    @test sites == [
        "path.segments[1].meta[1].distribution" => 2,
        "path.segments[2].radius" => 2,
        "path.segments[2].angle" => 2,
        "path.segments[2].axis_angle" => 2,
        "path.segments[2].meta[1].distribution" => 2,
        "path.segments[3].jones[1].re" => 2,
        "path.segments[3].jones[1].im" => 2,
        "path.segments[3].jones[2].re" => 2,
        "path.segments[3].jones[2].im" => 2,
        "path.segments[3].jones[3].re" => 2,
        "path.segments[3].jones[3].im" => 2,
        "path.segments[3].jones[4].re" => 2,
        "path.segments[3].jones[4].im" => 2,
        "path.segments[4].twist" => 2,
        "path.spin_rates[1].offset" => 2,
        "path.spin_rates[1].phase" => 2,
        "cross_section.core_diameter_m" => 2,
        "cross_section.cladding_diameter_m" => 2,
        "cross_section.ellipticity_axis_ratio" => 2,
        "cross_section.ellipticity_axis_angle" => 2,
    ]
    # Containers outside a model: vector and tuple elements, dictionary keys.
    p = _ps_P(1.0, 2.0)
    @test Bifrost._mcm_particle_sites([p, (3.0, p)], "v") == ["v[1]" => 2, "v[2][2]" => 2]
    @test Bifrost._mcm_particle_sites(Dict(:k => p), "d") == ["d[k]" => 2]
    @test Bifrost._mcm_particle_sites(complex(p, 0.0), "z") == ["z.re" => 2, "z.im" => 2]
    @test isempty(Bifrost._mcm_particle_sites([1.0, (2.0, 3.0)], "v"))
end

# A scan of a scalar path allocates nothing per node: the result vector and the position
# stack are its only allocations, so a path of 2n rows costs exactly what n rows cost.
# Would catch a field or element read whose type the compiler cannot know (each such read
# boxes the value on the heap), or a label built before knowing a site is there. Before
# the walk was unrolled per type it allocated about 150 B per segment.
function _ps_scalar_path(n)
    path = PathModel()
    for k in 1:n
        straight!(path; length = 0.1, meta = [MetaAdd(:T_K, 1.0)])
        rotator!(path, Canonical.rotator((0.5, 0.5, 0.5, 0.5)))
        bend!(path; radius = 0.3, angle = 0.05, axis_angle = 0.2)
        straight!(path; length = 0.1, twist = 0.2)
    end
    straight!(path; length = 0.1)
    labframe!(path)
    return FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15).path
end
_ps_scan(p) = Bifrost._mcm_particle_sites(p, "path")

@testset "scanning a scalar path allocates nothing per node (T-GUARDRAIL)" begin
    p1, p2 = _ps_scalar_path(50), _ps_scalar_path(100)
    @test isempty(_ps_scan(p1)) && isempty(_ps_scan(p2))
    @test @allocated(_ps_scan(p2)) == @allocated(_ps_scan(p1))
end

# The walk skips a value whose type rules out `Particles` without reading it. A
# `StaticParticles` is isbits, so it can sit inside a static array or an isbits struct; the
# skip must not hide it there.
struct _PsHolder
    a::Float64
    b::StaticParticles{Float64,2}
end

@testset "the type-level skip cannot hide StaticParticles (T-GUARDRAIL)" begin
    sp = StaticParticles([1.0, 2.0])
    @test Bifrost._mcm_particle_sites(SVector(1.0, 2.0), "s") == Pair{String,Int}[]
    @test Bifrost._mcm_particle_sites(SVector(sp, sp), "s") == ["s[1]" => 2, "s[2]" => 2]
    @test Bifrost._mcm_particle_sites(_PsHolder(1.0, sp), "h") == ["h.b" => 2]
    @test Bifrost._mcm_particle_sites((1.0, SVector(sp)), "t") == ["t[2][1]" => 2]
    @test Bifrost._mcm_holds_no_particles(SMatrix{2,2,ComplexF64,4})
    @test Bifrost._mcm_holds_no_particles(NTuple{3,Float64})
    @test !Bifrost._mcm_holds_no_particles(SVector{2,StaticParticles{Float64,2}})
    @test !Bifrost._mcm_holds_no_particles(_PsHolder)
    @test !Bifrost._mcm_holds_no_particles(Vector{Real})
end

# A scalar solve scans the model's path once. The probe is a `Real` payload on a segment's
# meta whose method of the walk counts its visits, so one visit is one scan of the path. A
# projection that read each segment again would add one visit. Before the scan was
# handed on, the same solve visited the probe 12 times.
struct _PsProbe <: Real end
# Atomic: a sampled solve builds its lanes on tasks, which may visit the probe at once.
const _PS_VISITS = Threads.Atomic{Int}(0)
Bifrost._mcm_particle_sites!(sites::Vector{Pair{String,Int}}, ::_PsProbe,
                             ::Vector{Bifrost._SiteKey}) =
    (Threads.atomic_add!(_PS_VISITS, 1); sites)

function _ps_probe_model()
    path = PathModel()
    straight!(path; length = 0.5, meta = [MetaAdd(:probe, _PsProbe())])
    rotator!(path, Canonical.rotator((0.5, 0.5, 0.5, 0.5)))
    straight!(path; length = 0.5)
    labframe!(path)
    return FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15)
end

function _ps_visits(f)
    f()
    _PS_VISITS[] = 0
    f()
    return _PS_VISITS[]
end

@testset "a scalar solve scans the path once (T-GUARDRAIL)" begin
    model = _ps_probe_model()
    @test _ps_visits(_ps_probe_model) == 1
    onproblem() = solve(PropagationProblem(model, 1550e-9; quantities = (:J,)))
    @test _ps_visits(() -> solve(model)) == 1
    @test _ps_visits(onproblem) == 1
end

# A sampled solve reads the model's sites once, not once per lane. The probe sits on the
# meta of a segment that holds `Particles`; each lane visits it 3 times: the projection
# reads the segment and then its meta, and the lane's build checks the projected segment
# holds none. Before the sites were read once per solve, each lane visited it 5 times.
function _ps_sampled_visits(nsamples)
    group = ParticleGroup()
    newparticle!(group, "dL", Uniform(0.0, 0.01))
    draw, dL = solve(group; nsamples)
    dL.particles .= [0.0071, 0.0013, 0.0094, 0.0038, 0.0057][1:nsamples]
    path = PathModel()
    straight!(path; length = 0.5 + dL, meta = [MetaAdd(:probe, _PsProbe())])
    straight!(path; length = 0.5)
    labframe!(path)
    model = FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15)
    return _ps_visits(() -> solve(model; uncertainty = draw))
end

@testset "a sampled solve reads the model's sites once (T-GUARDRAIL)" begin
    @test _ps_sampled_visits(5) - _ps_sampled_visits(3) == 2 * 3
end
