using UUIDs: UUID, uuid4

# Distribution definitions are held as a joint registration, not as separate
# component distributions. A draw is sampled once and then split by component.
struct _ParticleRegistration{D}
    names::Tuple{Vararg{String}}
    distribution::D
    shape::Symbol
end

"""
    ParticleGroup()

Register distributions with [`newparticle!`](@ref), then call
`solve(group; nsamples)` to draw aligned MonteCarloMeasurements `Particles`.
The first successful draw freezes the registered distribution definitions.
"""
mutable struct ParticleGroup
    _registrations::Vector{_ParticleRegistration}
    _frozen::Bool
end

ParticleGroup() = ParticleGroup(_ParticleRegistration[], false)

"""
    ParticleGroupSolution

Sampling provenance for one draw. `registrations` holds snapshots of registered
names and distributions; `nsamples` and `sampling_method` describe the draw.
Each successful solve has a distinct `identity`.
"""
struct ParticleGroupSolution
    identity::UUID
    registrations::Tuple
    nsamples::Int
    sampling_method::Symbol
end

_distribution_shape(::Distributions.Censored) =
    throw(ArgumentError("censored distributions are not supported"))
_distribution_shape(::UnivariateDistribution) = (:scalar, 1)
_distribution_shape(d::MultivariateDistribution) = (:vector, length(d))
_distribution_shape(d::TruncatedMvDistribution) = (:vector, length(d))
_distribution_shape(d) = throw(ArgumentError("unsupported distribution type $(typeof(d))"))

"""
    newparticle!(group, name, distribution)
    newparticle!(group, names::Tuple, distribution)

Register a scalar distribution with one name, or a joint vector distribution
with one name per component. Separately registered distributions are sampled
independently. Matrix-valued draws and censored distributions are unsupported.
"""
function newparticle!(group::ParticleGroup, names, distribution)
    group._frozen && throw(ArgumentError("a sampled ParticleGroup cannot be modified"))
    shape, ncomponents = _distribution_shape(distribution)
    raw_names = names isa AbstractString ? (names,) : names
    raw_names isa Tuple && all(n -> n isa AbstractString && !isempty(n), raw_names) ||
        throw(ArgumentError("names must be nonempty strings or a tuple of them"))
    shape == :scalar && !(names isa AbstractString) &&
        throw(ArgumentError("a scalar distribution requires one name"))
    shape == :vector && !(names isa Tuple) &&
        throw(ArgumentError("a joint distribution requires a tuple of names"))
    ncomponents > 0 && length(raw_names) == ncomponents ||
        throw(ArgumentError("registered name count must match distribution components"))
    clean_names = Tuple(String(n) for n in raw_names)
    length(unique(clean_names)) == length(clean_names) ||
        throw(ArgumentError("registered names must be unique"))
    existing = Set(n for reg in group._registrations for n in reg.names)
    any(n -> n in existing, clean_names) &&
        throw(ArgumentError("a parameter name is already registered"))
    push!(group._registrations, _ParticleRegistration(clean_names, distribution, shape))
    return group
end

function _draw_components(reg::_ParticleRegistration, n::Int)
    draws = rand(reg.distribution, n)
    if reg.shape == :scalar
        draws isa AbstractVector && length(draws) == n && eltype(draws) <: Real ||
            throw(ArgumentError("scalar distribution must return $n real values"))
        return (Particles(collect(draws)),)
    end
    draws isa AbstractMatrix && size(draws) == (length(reg.names), n) &&
        eltype(draws) <: Real ||
        throw(ArgumentError("joint distribution must return a real component-by-sample matrix"))
    return Tuple(Particles(collect(view(draws, i, :))) for i in axes(draws, 1))
end

"""
    solve(group::ParticleGroup; nsamples)

Draw each registration using Julia's default random-number generator. Return a
`ParticleGroupSolution` followed by one `Particles` value per named component,
in registration and component order. All values at position `i` belong to the
same realization. Repeated solves create distinct identities; `nsamples` may
change between solves.
"""
function solve(group::ParticleGroup; nsamples::Integer)
    nsamples > 0 || throw(ArgumentError("nsamples must be positive"))
    n = Int(nsamples)
    configuration = deepcopy(group._registrations)
    components = Any[]
    for registration in deepcopy(configuration)
        append!(components, _draw_components(registration, n))
    end
    solution = ParticleGroupSolution(uuid4(), Tuple(deepcopy(configuration)),
                                     n, :rand)
    if !group._frozen
        group._registrations = configuration
        group._frozen = true
    end
    return (solution, components...)
end
