# FiberModel: the unbuilt authored model, and the scalar projections that make
# geometry construction scalar-only.
#
# Geometry and connector code (`build`, the placement loop, the connector solve)
# accept only deterministic values. Uncertainty (`Particles`) therefore
# lives on the *model* — the authored spec plus cross section — and is
# resolved before any geometry exists:
#
# - `scalarize(model, i)` replaces every ensemble value with its `i`-th aligned
#   particle, yielding a fully scalar model (the ensemble execution builds one
#   such lane per particle; docs/src/solve-workflow.md);
# - `_nominal_realization(model)` projects every ensemble value to its mean,
#   defining the reference grid the ensemble solve integrates on.
#
# All ensemble values in one model must share a single aligned particle count —
# independently indexing two `Particles` values would destroy their joint
# correspondence. `particle_count` validates this invariant.

# The argument by which an internal caller states it has checked the model's ensemble
# sizes; not exported, so no public call can skip that check.
struct _EnsembleScanned end

"""
    FiberModel

Store an authored path with its cross section and deterministic reference
temperature before building geometry. The model snapshots the authored path.

A `FiberModel` is the uncertainty-carrying form of a fiber: any model value —
segment fields, `MetaAdd`/`MetaMul` payloads (including `MetaAdd(:T_K, …)` and
`MetaAdd(:tension, …)`), start coordinates, connector targets, spin and twist rates,
cross-section fields — may be a `MonteCarloMeasurements.Particles` ensemble. All ensemble
values must share one aligned particle count (see [`particle_count`](@ref));
`T_ref_K` must be deterministic (uncertain temperature belongs on segment
`:T_K` meta).

Sample distributions through `ParticleGroup` to obtain aligned `Particles`
and a realized draw; a raw distribution is not a model field value.
`Fiber(model)` builds a scalar model. `solve(model; uncertainty = draw)`
applies to a `PathModel` model and retains its physical samples.
Sinusoidal spin parameters may be aligned `Particles` on either route.

Use `scalarize(fiber, i)` to select a physical sample. Request optical
propagation with `solve(PropagationProblem(fiber, λ_m; quantities = (:J,)))`.
"""
struct FiberModel
    # The authored path — what `Fiber(model)` builds, so a model builds exactly as its
    # path binds directly.
    path::PathBuilder
    cross_section::FiberCrossSection
    T_ref_K::Float64
    spin::Union{Nothing,Real,_SinusoidalSpinRate}
    _physical_path::Bool

    function FiberModel(path::PathBuilder, cross_section::FiberCrossSection,
                        T_ref_K::Real, physical_path::Bool = false)
        model = FiberModel(path, cross_section, T_ref_K, physical_path, _EnsembleScanned())
        particle_count(model)   # throws on misaligned ensemble sizes
        return model
    end

    # Skips the ensemble-size check, for a caller that has scanned the path itself or
    # built it by projection from a scanned one.
    function FiberModel(path::PathBuilder, cross_section::FiberCrossSection,
                        T_ref_K::Real, physical_path::Bool, ::_EnsembleScanned)
        _validate_T_ref_K(T_ref_K)
        _validate_model_path(path)
        _validate_model_meta_payloads(path)
        spin = physical_path ? path.spin_rates[1] : nothing
        return new(path, cross_section, Float64(T_ref_K), spin, physical_path)
    end
end

FiberModel(pb::PathBuilder; cross_section::FiberCrossSection,
           T_ref_K = FIBER_T_REF_K_DEFAULT) =
    FiberModel(deepcopy(pb), cross_section, T_ref_K)

# A PathModel requires an explicit reference temperature; the PathBuilder method above
# defaults it.
"""
    FiberModel(path::PathModel; cross_section, T_ref_K, spin = nothing)

Bind authored lab-origin geometry to a cross section and its deterministic
reference temperature. `spin` is a manufacturing-spin rate in radians per
reference metre: `nothing`, a real constant, or a named tuple with `offset`,
`amplitude`, `wavenumber`, and `phase` for
`offset + amplitude * sin(wavenumber * s + phase)`. The model snapshots the
authored path. Each numeric parameter may carry aligned `Particles`. Throws an
`ArgumentError` for a callable `spin`.
"""
function FiberModel(path::PathModel; cross_section::FiberCrossSection, T_ref_K,
                    spin = nothing)
    rate = _author_spin(spin, "spin")
    builder = deepcopy(path._builder)
    length(builder.spin_rates) == 1 || throw(ArgumentError(
        "PathModel spin belongs on FiberModel and cannot use path spin runs"))
    builder.spin_rates[1] = rate
    return FiberModel(builder, cross_section, T_ref_K, true)
end

function Base.show(io::IO, m::FiberModel)
    n = particle_count(m)
    tag = n === nothing ? "scalar" : "$n particles"
    _bifrost_show_compact(io, "FiberModel",
        (_bifrost_plural(length(m.path.segments), "segment"), tag))
end

function Base.show(io::IO, ::MIME"text/plain", m::FiberModel)
    n = particle_count(m)
    rows = (
        ("path", sprint(show, m.path)),
        ("cross_section", sprint(show, m.cross_section)),
        ("T_ref_K", m.T_ref_K),
        ("particle_count", n === nothing ? "scalar (no uncertainty)" : n),
    )
    _bifrost_show_full(io, "FiberModel", rows)
end

# ----------------------------
# Model validation
# ----------------------------

# The path must hold geometry to build.
_validate_model_path(pb::PathBuilder) = isempty(pb.segments) &&
    throw(ArgumentError("FiberModel: the PathBuilder holds no segment; append at " *
                        "least one segment"))

# Every MetaAdd/MetaMul payload must be a Real (deterministic scalar or
# Particles). Raw distribution objects cannot flow through `meta_combine`
# arithmetic and would silently decouple from the model's particle alignment.
function _check_meta_payloads(meta, segment_index::Int)
    for m in meta
        (m isa MetaAdd || m isa MetaMul) || continue
        m.distribution isa Real || throw(ArgumentError(
            "FiberModel: $(nameof(typeof(m)))(:$(m.symbol), …) on segment $segment_index " *
            "carries a $(typeof(m.distribution)) payload; only Real payloads " *
            "are supported. Wrap a distribution as Particles(n, dist) so the " *
            "ensemble size and joint particle alignment are explicit."))
    end
    return nothing
end

function _validate_model_meta_payloads(pb::PathBuilder)
    for (j, seg) in enumerate(pb.segments)
        _check_meta_payloads(segment_meta(seg), j)
    end
    return nothing
end

# ----------------------------
# Ensemble structure
# ----------------------------

# Every ensemble site in the model, as label => particle-count pairs.
_model_particle_sites(model::FiberModel) = vcat(
    _mcm_particle_sites(model.path, "path"),
    _mcm_particle_sites(model.cross_section, "cross_section"),
)

"""
    particle_count(model::FiberModel) -> Union{Nothing, Int}

The aligned ensemble size shared by every `Particles` value in the model, or
`nothing` for a fully deterministic model. Throws when two model values carry
different particle counts — mixed ensemble sizes have no joint interpretation.
"""
function particle_count(model::FiberModel)
    sites = _model_particle_sites(model)
    isempty(sites) && return nothing
    counts = unique(last.(sites))
    length(counts) == 1 && return counts[1]
    listed = join(("$(l) has $(n) particles" for (l, n) in sites), ", ")
    throw(ArgumentError(
        "FiberModel: mismatched ensemble sizes — $listed. All uncertain model " *
        "values must share one aligned particle count."))
end

# ----------------------------
# Scalar projection
# ----------------------------

# The group-aware realization of a `Particles` value. A zero index selects the nominal
# mean; positive indices select physical samples.
struct _GroupProjection
    group::Union{Nothing,ParticleGroupSolution}
    index::Int
end

function (projection::_GroupProjection)(p)
    group = projection.group
    group === nothing && throw(ArgumentError(
        "particle-valued input requires an uncertainty group at solve"))
    n = _mcm_nparticles(p)
    location = iszero(projection.index) ? "nominal realization" : "sample $(projection.index)"
    n == group.nsamples || throw(ArgumentError(
        "$location: particle count $n does not match the uncertainty group's $(group.nsamples) samples"))
    return iszero(projection.index) ? _mcm_pmean(p) : p.particles[projection.index]
end

"""
    _projected(x, resolve) -> value
    _scalarized(x, i) -> value

Structural ensemble projection: replace every `Particles` value reachable in
`x` with `resolve(x)` — its `i`-th particle for `_scalarized(x, i)`, its
ensemble mean for [`_nominal_realization`](@ref) — rebuilding containers and
model structs around the projected leaves. Values that carry no ensemble
content are returned unchanged (same object). Uncertainty-carrying types without a
reconstruction method error loudly rather than being silently passed through.
"""
function _projected(x, resolve::F) where {F}
    _mcm_is_particles(x) && return resolve(x)
    x isa _SinusoidalSpinRate && return _SinusoidalSpinRate(
        (_projected(getfield(x, name), resolve) for name in fieldnames(typeof(x)))...)
    if x isa Complex
        return complex(_projected(real(x), resolve), _projected(imag(x), resolve))
    end
    x isa Union{Number, Nothing, Missing, AbstractString, Symbol, Char} && return x
    x isa Tuple && return map(v -> _projected(v, resolve), x)
    if x isa AbstractArray
        return [_projected(x[k], resolve) for k in eachindex(x)]
    end
    # Structs: untouched when they carry no ensemble content, else rebuilt by a
    # type-specific method below.
    isempty(_mcm_particle_sites(x, "x")) && return x
    return _projected_struct(x, resolve)
end

_scalarized(x, i::Int) = _projected(x, p -> p.particles[i])

# Internal preparation for the group-aware solve. A sample takes `lab_point`, by default
# `_labframe_point(model)`, as its omitted lab point. The nominal leaves it omitted unless
# given one: its own build reads the point from its own rows, which are the nominal's.
# `sites` must be `_model_particle_sites(model)`. A model that holds no `Particles` is not
# projected.
function _group_project_model(model::FiberModel,
                              group::Union{Nothing,ParticleGroupSolution}, index::Int;
                              lab_point = nothing, sites = _model_particle_sites(model))
    model._physical_path || throw(ArgumentError("group projection requires a PathModel"))
    index >= 0 || throw(ArgumentError("sample index must be nonnegative"))
    if group !== nothing && index > group.nsamples
        throw(ArgumentError("sample index $index is outside 1:$(group.nsamples)"))
    end
    if !isempty(sites)
        group === nothing && throw(ArgumentError(
            "particle-valued input requires an uncertainty group at solve"))
        for (label, n) in sites
            n == group.nsamples || throw(ArgumentError(
                "$label has $n particles; the uncertainty group has $(group.nsamples) samples"))
        end
    end
    iszero(index) || lab_point !== nothing || (lab_point = _labframe_point(model))
    isempty(sites) && return FiberModel(_with_lab_point(model.path, lab_point),
                                        model.cross_section, model.T_ref_K, true,
                                        _EnsembleScanned())
    projection = _GroupProjection(group, index)
    path = _with_lab_point(_projected_struct(model.path, projection), lab_point)
    cross_section = _projected(model.cross_section, projection)
    return FiberModel(path, cross_section, model.T_ref_K, true, _EnsembleScanned())
end

_projected_struct(x, resolve) = throw(ArgumentError(
    "FiberModel projection: no method for uncertainty-carrying $(typeof(x)); " *
    "supported model values are path segments, meta annotations, PathBuilders, " *
    "and step-index cross sections."))

# Generic segment: project every non-meta field in declaration order and
# rebuild through the shared outer-constructor helper; JumpTo has a keyword
# constructor and is rebuilt explicitly.
function _projected_struct(seg::AbstractPathSegment, resolve)
    keep = filter(!=(:meta), fieldnames(typeof(seg)))
    vals = map(f -> _projected(getfield(seg, f), resolve), keep)
    return _reconstruct_segment(seg, vals, _projected(segment_meta(seg), resolve))
end

# An uncertain rotator's samples are rotations and their mean is not one. A sample takes
# its own matrix, which the deterministic constructor checks in SU(2); the nominal keeps
# the rotator's site and no matrix.
function _projected_struct(seg::RotatorSegment, resolve)
    meta = _projected(segment_meta(seg), resolve)
    J = seg.jones
    isempty(_mcm_particle_sites(J, "jones")) && return RotatorSegment(J; meta)
    _projection_is_nominal(resolve) && return RotatorSegment(_JonesPerSample(); meta)
    return RotatorSegment(JonesMatrix([_projected(J[i, j], resolve)
                                       for i in axes(J, 1), j in axes(J, 2)]); meta)
end

# Whether `resolve` projects onto the nominal realization rather than onto one sample.
_projection_is_nominal(::typeof(_mcm_pmean)) = true
_projection_is_nominal(projection::_GroupProjection) = iszero(projection.index)
_projection_is_nominal(_) = false

_projected_struct(seg::JumpTo, resolve) = JumpTo(
    _projected(seg.point, resolve);
    incoming_tangent = _projected(seg.incoming_tangent, resolve),
    min_bend_radius = _projected(seg.min_bend_radius, resolve),
    joint_angle = _projected(seg.joint_angle, resolve),
    twist = _projected(seg.twist, resolve),
    meta = _projected(seg.meta, resolve),
)

_projected_struct(m::MetaAdd, resolve) =
    MetaAdd(m.symbol, _projected(m.distribution, resolve))
_projected_struct(m::MetaMul, resolve) =
    MetaMul(m.symbol, _projected(m.distribution, resolve))

# Every field projected, through the positional (reconstruction) constructor; the spin
# runs and their rates are projected like any other value.
_projected_struct(pb::PathBuilder, resolve) =
    PathBuilder(map(f -> _projected(getfield(pb, f), resolve), fieldnames(PathBuilder))...)

_projected_struct(xs::StepIndexCrossSection, resolve) = StepIndexCrossSection(
    xs.core_material,
    xs.cladding_material,
    _projected(xs.core_diameter_m, resolve),
    _projected(xs.cladding_diameter_m, resolve);
    manufacturer = xs.manufacturer,
    model_number = xs.model_number,
    ellipticity_axis_ratio = _projected(xs.ellipticity_axis_ratio, resolve),
    ellipticity_axis_angle = _projected(xs.ellipticity_axis_angle, resolve),
)

"""
    scalarize(model::FiberModel, i::Integer) -> FiberModel

The scalar realization of `model` at aligned particle index `i`: every
`Particles` value anywhere in the model is replaced by its `i`-th particle, so
the result carries no uncertainty and can be built and propagated as an
ordinary scalar fiber (`Fiber(scalarize(model, i))`). One index selects the
whole joint realization — per-value index mixing is deliberately impossible.

A fully deterministic model is returned unchanged for any `i`.
"""
function scalarize(model::FiberModel, i::Integer)
    n = particle_count(model)
    n === nothing && return model
    1 <= i <= n || throw(ArgumentError(
        "scalarize: particle index $i is outside 1:$n"))
    return FiberModel(
        _with_lab_point(_scalarized(model.path, Int(i)), _labframe_point(model)),
        _scalarized(model.cross_section, Int(i)),
        model.T_ref_K,
        model._physical_path,
    )
end

# The point an omitted terminal lab point takes in every lane of `model`: LAB_OFFSET_DEFAULT
# beyond where the model's mean physical fiber ends before the connector. `nothing` when
# the model omits no lab point.
function _labframe_point(model::FiberModel)
    model._physical_path && _omits_lab_point(model.path) || return nothing
    nominal = _projected(model.path, _mcm_pmean)
    cross_section = _projected(model.cross_section, _mcm_pmean)
    _assert_scalar_fiber_inputs(vcat(_mcm_particle_sites(nominal, "path"),
                                     _mcm_particle_sites(cross_section, "cross_section")))
    return _lab_prefix(nominal, cross_section, model.T_ref_K).point
end

"""
    particle_count(fiber::Fiber)

Return the number of retained samples, or `nothing` for a scalar fiber.
"""
particle_count(fiber::Fiber) = getfield(fiber, :_samples) === nothing ? nothing :
                              length(getfield(fiber, :_samples))

"""
    scalarize(fiber::Fiber, i::Integer)

Select an already realized sample, retaining its group and original sample
index. A scalar fiber is returned unchanged.
"""
function scalarize(fiber::Fiber, i::Integer)
    samples = getfield(fiber, :_samples)
    samples === nothing && return fiber
    1 <= i <= length(samples) || throw(ArgumentError(
        "scalarize: particle index $i is outside 1:$(length(samples))"))
    return samples[i]
end

"""
    _nominal_realization(model::FiberModel) -> FiberModel

The ensemble-mean realization: it recursively projects every Particles value
in the path with _mcm_pmean (including MetaAdd and MetaMul payloads),
giving the deterministic model whose build is the nominal geometry.
The mean of an uncertain rotator's samples is not a rotation, so its nominal keeps the
rotator's site and no Jones matrix; reading that matrix throws.
A fully deterministic model is returned unchanged.
"""
function _nominal_realization(model::FiberModel)
    n = particle_count(model)
    n === nothing && return model
    return FiberModel(
        _with_lab_point(_projected(model.path, _mcm_pmean), _labframe_point(model)),
        _projected(model.cross_section, _mcm_pmean),
        model.T_ref_K,
        model._physical_path,
    )
end

# ----------------------------
# Scalar binding
# ----------------------------

# Shared guard used by `Fiber(model)` and the direct `Fiber(pb)` entry point:
# geometry binding is scalar-only.
function _assert_scalar_fiber_inputs(sites::Vector{Pair{String,Int}})
    isempty(sites) && return nothing
    listed = join(first.(sites), ", ")
    throw(ArgumentError(
        "Fiber: geometry binding is scalar-only, but the inputs carry MCM " *
        "Particles at: $listed. Wrap the authored spec in FiberModel and use " *
        "solve(model; uncertainty = draw) to realize its samples."))
end

"""
    Fiber(model::FiberModel) -> Fiber

The boundary crossing from model to geometry: build the fiber of a fully
deterministic model. Use `solve(model; uncertainty = draw)` for a sampled model
and `scalarize(fiber, i)` to select a physical realization.
"""
function Fiber(model::FiberModel)
    _assert_scalar_fiber_inputs(_model_particle_sites(model))
    return _fiber_scalar_model(model)
end

# `Fiber(model)` for a model already known to hold no `Particles`.
function _fiber_scalar_model(model::FiberModel)
    fiber = Fiber(_build_model_path(model.path, model.cross_section, model.T_ref_K);
                  cross_section = model.cross_section, T_ref_K = model.T_ref_K)
    model._physical_path && _validate_physical_bend_radius(fiber.path)
    has_labframe = model._physical_path &&
                   last(model.path.segments) isa _LabFrameConnectorSpec
    # The path is the one `fiber` was bound to, so its row table is reused.
    return Fiber(fiber.path, fiber.cross_section, fiber.T_ref_K, fiber.s_start,
                 fiber.s_end, model._physical_path, has_labframe, nothing, nothing,
                 nothing, nothing, _fiber_features(fiber.path, model._physical_path),
                 fiber._rows)
end
