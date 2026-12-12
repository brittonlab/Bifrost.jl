# FiberCrossSection (from FiberCS) and the path geometry API (from
# PathGeometry) are brought into scope by the FiberPath submodule in Bifrost.jl.

"""
    FiberPath

Fiber assembly: binds an authored path to a cross section and assembles the local
Jones generators `K(s)` and `Kω(s)` of `dJ/ds = K(s) J`.

# Sign conventions

This is the single statement of the fiber generators' sign conventions. The time sign
and the circular handedness they rest on are those of [`Bifrost.PolarizationMath`](@ref):
`e^{−iωt}`, so propagation multiplies an amplitude by `e^{+iβs}`; handedness judged
looking toward the source.

- **Jones basis.** The first component lies along the transported Bishop leg `e1(s)`,
  the second along `e2(s)`. An axis angle `φ` is measured from `e1` toward `e2`.
- **Linear birefringence** is signed, `Δβ ≡ β(axis at φ) − β(axis at φ + π/2)`, so
  `Δβ > 0` makes the axis at `φ` the slow one. Its generator
  ([`linear_birefringence_generator`](@ref)) is

      K_ℓ = (iΔβ/2) [cos 2φ   sin 2φ
                     sin 2φ  −cos 2φ]

  and advances the axis at `φ` with phase `+Δβ/2` per unit length.
- **Circular birefringence** is signed, `Δβc ≡ β_LC − β_RC`. Its generator
  ([`circular_birefringence_generator`](@ref)) is the real rotation generator

      K_c = (Δβc/2) [ 0  1
                     −1  0]

  whose left-circular eigenstate `[1, i]` advances with phase `+Δβc/2` per unit
  length. A linear state's azimuth (from `e1` toward `e2`) evolves as
  `ψ(s) = ψ(0) − Δβc·s/2`.

Enforced by `test/test_birefringence_signs.jl`.
"""
FiberPath

"""
    Fiber

A fiber built from a [`FiberModel`](@ref): its path, with every segment placed and every
thermal and tension strain applied; its cross section; and the reference temperature
`T_ref_K`, in kelvin. It spans arc length `s_start = 0` to `s_end`, in meters.

`solve(model)` builds a `Fiber` from a model, and keeps the samples of an uncertain one. A
`Fiber` holds no wavelength, so one fiber serves a `PropagationProblem` at each wavelength
without being rebuilt. A segment carrying `MetaAdd(:T_K, shift)` is at `T_ref_K + shift`,
which [`temperature`](@ref) reports.

```julia
path = PathModel()
straight!(path; length = 5.0)
bend!(path; radius = 4.458, angle = π / 2, meta = [MetaAdd(:T_K, 2.0)])  # 2 K above T_ref_K
straight!(path; length = 8.0)
labframe!(path; min_bend_radius = 0.1)
fiber = solve(FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15))
solution = solve(PropagationProblem(fiber, 1550e-9; quantities = (:dgd,)))
```
"""
struct Fiber{P,T,S,X<:FiberCrossSection}
    path::P
    cross_section::X
    T_ref_K::T
    s_start::S
    s_end::S
    _physical_path::Bool
    _has_labframe::Bool
    uncertainty::Union{Nothing,ParticleGroupSolution}
    sample_index::Union{Nothing,Int}
    _samples::Union{Nothing,Vector{Fiber}}
    _nominal::Union{Nothing,Fiber}
    _features::Union{Nothing,Vector{Vector{Float64}}}
    _rows::Union{Nothing,_RowTable}
end

# Preserve the five-field construction used by pathless legacy spectra.
Fiber(path, cross_section::FiberCrossSection, T_ref_K, s_start, s_end) =
    Fiber(path, cross_section, T_ref_K, s_start, s_end, false, false)

Fiber(path, cross_section::FiberCrossSection, T_ref_K, s_start, s_end,
      physical_path::Bool, has_labframe::Bool) =
    Fiber(path, cross_section, T_ref_K, s_start, s_end, physical_path, has_labframe,
          nothing, nothing, nothing, nothing)

# Physical geometry is resolved once. Its feature locations belong to that realization,
# alongside the path's existing placement and transport tables. Reuse them across
# wavelengths and budget refinements; the returned breakpoint union is still fresh.
function Fiber(path, cross_section::FiberCrossSection, T_ref_K, s_start, s_end,
               physical_path::Bool, has_labframe::Bool, uncertainty, sample_index,
               samples, nominal)
    return Fiber(path, cross_section, T_ref_K, s_start, s_end, physical_path,
                 has_labframe, uncertainty, sample_index, samples, nominal,
                 _fiber_features(path, physical_path),
                 path isa Path ? _RowTable(path) : nothing)
end

# The feature locations of each row of a physical fiber's path; `nothing` otherwise. Each
# is copied to its exact size, since the fiber retains them.
_fiber_features(path, physical_path::Bool) = physical_path ?
    [copy(_segment_feature_positions(path, c)) for c in eachindex(path.seg)] : nothing

function Base.getproperty(f::Fiber, name::Symbol)
    if (name === :path || name === :cross_section) && getfield(f, :_samples) !== nothing
        throw(ArgumentError("select a physical sample with scalarize(fiber, i) before accessing $name"))
    end
    return getfield(f, name)
end

# Attach the draw and original index to an already constructed scalar fiber.
function _fiber_with_provenance(f::Fiber, group::ParticleGroupSolution, index::Int)
    getfield(f, :_samples) === nothing || throw(ArgumentError("expected a scalar fiber"))
    return Fiber(f.path, f.cross_section, f.T_ref_K, f.s_start, f.s_end,
                 f._physical_path, f._has_labframe, group, index, nothing, nothing,
                 f._features, f._rows)
end

function _validate_fiber_samples(samples::AbstractVector{<:Fiber}, group::ParticleGroupSolution)
    length(samples) == group.nsamples || throw(ArgumentError("sample count does not match uncertainty group"))
    all(i -> samples[i].uncertainty !== nothing &&
             samples[i].uncertainty.identity == group.identity && samples[i].sample_index == i &&
             getfield(samples[i], :_samples) === nothing, eachindex(samples)) ||
        throw(ArgumentError("sample fibers must retain group identity and sample order"))
    return nothing
end

function _sampled_fiber(nominal::Fiber, samples::AbstractVector{<:Fiber},
                        group::ParticleGroupSolution)
    _validate_fiber_samples(samples, group)
    return Fiber(nominal.path, nominal.cross_section, nominal.T_ref_K, nominal.s_start,
                 nominal.s_end, nominal._physical_path, nominal._has_labframe,
                 group, nothing, Fiber[samples...], nominal, nominal._features,
                 nominal._rows)
end

function _validate_retained_fiber(f::Fiber)
    samples = getfield(f, :_samples)
    samples === nothing && return nothing
    group = f.uncertainty
    group === nothing && throw(ArgumentError("sampled fiber requires an uncertainty group"))
    _validate_fiber_samples(samples, group)
    getfield(f, :_nominal) === nothing && throw(ArgumentError("sampled fiber requires a nominal reference"))
    return nothing
end

function _fiber_uncertainty(f::Fiber, supplied::Union{Nothing,ParticleGroupSolution})
    inherited = f.uncertainty
    if inherited !== nothing && supplied !== nothing && inherited.identity != supplied.identity
        throw(ArgumentError("supplied uncertainty group conflicts with the fiber's group"))
    end
    return inherited === nothing ? supplied : inherited
end

function _require_labframe(f::Fiber)
    f._physical_path && !f._has_labframe && throw(ArgumentError(
        "optical calculations on a PathModel require a terminal labframe! connector"))
    return nothing
end

function Base.show(io::IO, f::Fiber)
    samples = getfield(f, :_samples)
    samples === nothing || return _bifrost_show_compact(io, "Fiber",
        (string(length(samples), " samples"),))
    _bifrost_show_compact(io, "Fiber",
        (_cross_section_label(f.cross_section),
         string("s ∈ [", _bifrost_round(f.s_start), ", ",
                _bifrost_round(f.s_end), "] m")))
end

function Base.show(io::IO, ::MIME"text/plain", f::Fiber)
    samples = getfield(f, :_samples)
    samples === nothing || return _bifrost_show_full(io, "Fiber",
        (("samples", length(samples)), ("T_ref_K", f.T_ref_K)))
    path_repr = isnothing(f.path) ? "<stripped — see FiberPropagationSweep.fiber>" :
                                    sprint(show, f.path)
    rows = (
        ("cross_section", sprint(show, f.cross_section)),
        ("path", path_repr),
        ("T_ref_K", _bifrost_round(f.T_ref_K)),
        ("domain", string("s ∈ [", _bifrost_round(f.s_start), ", ",
                          _bifrost_round(f.s_end), "] m")),
    )
    _bifrost_show_full(io, "Fiber", rows)
end

"""
    FiberBendRadiusError

A realized segment violates the minimum bend radius. The error identifies
its segment, physical position, measured radius, and limit in metres.
"""
struct FiberBendRadiusError <: Exception
    segment_index::Int
    position_m::Float64
    radius_m::Float64
    limit_m::Float64
end

function Base.showerror(io::IO, err::FiberBendRadiusError)
    print(io, "segment ", err.segment_index, " at ", err.position_m,
          " m has bend radius ", err.radius_m, " m below ", err.limit_m, " m")
end

function _validate_physical_bend_radius(path::Path;
                                        limit_m = _PHYSICAL_FIBER_BEND_RADIUS_M_MIN)
    for c in eachindex(path.seg)
        path.L0[c] > 0 || continue
        segment = path.seg[c].segment
        radius = scale_m(segment)
        isnan(radius) && throw(ArgumentError("segment $c has an undefined curvature scale"))
        if radius < limit_m
            local_s = segment isa CatenarySegment ? arc_length(segment) / 2 : 0.0
            throw(FiberBendRadiusError(c, path.u0[c] + local_s, radius, limit_m))
        end
    end
    return nothing
end

function _validate_T_ref_K(T_ref_K)
    _mcm_is_particles(T_ref_K) && throw(ArgumentError(
        "Fiber: T_ref_K must be deterministic; put MCM temperature uncertainty " *
        "on segment meta as MetaAdd(:T_K, ΔT_K) instead."))
    return T_ref_K
end

function Fiber(
    path::Path;
    cross_section::FiberCrossSection,
    T_ref_K = FIBER_T_REF_K_DEFAULT,
)
    T_ref_K = _validate_T_ref_K(T_ref_K)
    _assert_scalar_fiber_inputs(_mcm_particle_sites(cross_section, "cross_section"))
    s_start_val = 0.0
    s_end_val   = Float64(arc_length(path))
    s_start, s_end = promote(s_start_val, s_end_val)
    @assert s_end > s_start "Fiber requires s_end > s_start"
    return Fiber{typeof(path),typeof(T_ref_K),typeof(s_start),typeof(cross_section)}(
        path,
        cross_section,
        T_ref_K,
        s_start,
        s_end,
        false,
        false,
        nothing,
        nothing,
        nothing,
        nothing,
        nothing,
        path isa Path ? _RowTable(path) : nothing,
    )
end

# ----------------------------
# Thermal (`:T_K`) interpretation — fiber-only
# ----------------------------
# :T_K is a foreign meta to the geometry layer because it cannot be resolved 
# without a material; Fiber is its sole interpreter. It specifies a temperature 
#excursion ΔT from T_ref_K. At build time, the fiber converts :T_K into a length 
#scaling τ = 1 + α_lin·ΔT using α_lin = cte(cladding_material, T_ref_K), bakes
#that into the affected segments, and lets the geometry build apply any remaining
#field-level MCM. Crucially it leaves :T_K on the segment
#(the geometry layer carries foreign meta inertly), so temperature(f, s) can 
#recover ΔT on demand at query time — no thermal state is stored on Fiber. 
#This allows for other  properties of the fiber to also be determined by 
#temperature (eg birefringence).

# (below) ΔT for a segment from its additive `:T_K` meta, or `nothing` when it carries
# none (the additive combine of 0.0 returns the unchanged baseline).
_segment_delta_T(seg) = (Δ = meta_combine(0.0, seg, :T_K); Δ === 0.0 ? nothing : Δ)

# ----------------------------
# Tension (`:tension`) interpretation — fiber-only
# ----------------------------
#
# `:tension` is a foreign meta exactly like `:T_K`: the geometry layer carries it
# inertly and the fiber is its sole interpreter. It is an *absolute* axial tension
# in Newtons and plays a dual role: it sets the segment's optical tension response
# (`_tension_term_local`) *and* an axial elongation of its length. At
# build time the fiber converts `F` into a length scaling `(1 + ε)` with the cross
# section's axial strain `_tension_strain(cross_section, F, T_ref_K)`, the strain
# `n_shift_tension_axial` takes too. Like `:T_K` it is *left on the segment*, so
# `tension(f, s)` recovers it on demand. This is the only place `:tension` is named.

# Axial tension (N) for a segment from its additive `:tension` meta, or `nothing`
# when it carries none.
_segment_tension(seg) = (F = meta_combine(0.0, seg, :tension); F === 0.0 ? nothing : F)

# Upper bound on the axial stress `F / (π·r_cladding²)` a `:tension` may impose: the
# minimum proof stress of ITU-T G.652 single-mode fiber, 0.69 GPa
# (bibkey:international2024a, Tables 1 and 2), or 100 kpsi, ≈ 0.93% strain in silica.
# The linear strain model is accurate to ~3% at 1% strain.
const _TENSION_PROOF_STRESS_Pa = 0.69e9

# Every `jumpto!` connector (`JumpTo`) in `segments` supports only
# `MetaAdd(:T_K, …)` (thermal expansion), `MetaAdd(:tension, …)` (axial elongation) and
# `Nickname`, stated as an allow-list. Any other meta — field-level perturbation, or a
# multiplicative `:T_K`/`:tension` — has no effect on a solved connector, so it is
# rejected loudly rather than silently ignored. (This lives in the fiber:
# distinguishing the supported additive meta from field MCM requires naming them,
# which the geometry layer must not do.)
function _validate_connector_meta(segments::AbstractVector{<:AbstractPathSegment})
    for (k, seg) in enumerate(segments)
        seg isa JumpTo || continue
        for m in seg.meta
            ok = m isa Nickname ||
                 (m isa MetaAdd && (m.symbol === :T_K || m.symbol === :tension))
            ok && continue
            what = hasproperty(m, :symbol) ? "$(nameof(typeof(m)))(:$(m.symbol))" :
                                             string(nameof(typeof(m)))
            throw(ArgumentError(
                "jumpto!: the connector at segment $k supports only MetaAdd(:T_K, …) " *
                "thermal or MetaAdd(:tension, …) elongation meta (and Nickname); got " *
                "$what. Field-level MetaAdd/MetaMul is not applied to a solved " *
                "connector."))
        end
    end
    return nothing
end

# Whether `seg` carries `:T_K` or `:tension` meta, whatever its value. Presence, not
# value, decides the expansion joints, so a fiber's length and end frame are continuous
# through ΔT = 0 and F = 0, where `_segment_delta_T` and `_segment_tension` read no strain.
# A `MetaMul` counts, so a factor alone reaches `_checked_factor`, which rejects it.
_carries_strain_meta(seg) = any(segment_meta(seg)) do m
    m isa Union{MetaAdd,MetaMul} && (m.symbol === :T_K || m.symbol === :tension)
end

"""
    _resolve_thermal_and_tension(pb::PathBuilder, cross_section::FiberCrossSection,
                                 T_ref_K; stop = lastindex(pb.segments))

Resolve the `:T_K` and `:tension` meta of the authored path `pb` into geometry. Bifrost
multiplies the length fields of each segment that carries either meta by its strain
factor

    τ = (1 + α_lin·ΔT)·(1 + ε),

where `α_lin` is the linear thermal expansion coefficient of the cladding glass at
`T_ref_K`, in kelvin, `ΔT` the segment's temperature excursion, and `ε` the axial strain
its tension produces. The segment keeps the meta as the record that `temperature(f, s)`
and `tension(f, s)` read. When any segment carries either meta, every connector, `JumpTo`
and `_LabFrameConnectorSpec` alike, instead holds the length `τ·L0` through its expansion
joint, where `L0` is its length in the unstrained build and `τ` is 1 for a connector with
no meta of its own. The cladding's `cte` and `youngs_modulus` are read only for a nonzero
value of the meta that needs them, so a plain fiber on a cladding with neither defined
still builds.

The return value is `(pb, strain_factors, connector_lengths, nominal)`: the resolved
`PathBuilder`; the strain factor of each segment, by which geometry evaluates material
spin; the length of each connector up to `stop`, for `build`; and the unstrained build,
placed up to `stop`, with the state to resume it from (`_build_rows`), or `nothing` for a
path with no connector. The last three are `nothing` when no segment carries either meta.
A connector after `stop` gets its length from the caller, who resumes the unstrained build
(`_build_perturbed`).

Meta that a `jumpto!` connector does not support throws an `ArgumentError`. A
`BuildSiteError` names the segment for a `MetaMul` of either key, either meta on a
rotator, a tension whose axial stress over the cladding exceeds
`_TENSION_PROOF_STRESS_Pa`, and a connector that the unstrained fiber cannot place.
"""
function _resolve_thermal_and_tension(
    pb::PathBuilder,
    cross_section::FiberCrossSection,
    T_ref_K;
    stop::Int = lastindex(pb.segments),
)
    segments = pb.segments
    _validate_connector_meta(segments)  # reject unsupported meta on every connector

    # No segment carries strain meta: no joints, no material lookups, no meta work.
    any(_carries_strain_meta, segments) || return (pb, nothing, nothing, nothing)
    any_thermal = any(seg -> _segment_delta_T(seg) !== nothing, segments)

    # Consult cladding CTE lazily, only when needed; the Young's moduli are read only
    # for a segment that carries tension.
    α_lin  = any_thermal ? cte(cross_section.cladding_material, T_ref_K) : nothing
    r₁ = r_cladding(cross_section)

    # Combined length factor for one segment from its `:T_K` (ΔT) and `:tension`
    # (F) meta; either may be absent (`nothing` → unit factor).
    _τ(ΔT, F) =
        (ΔT === nothing ? 1 : (1 + α_lin * ΔT)) *
        (F === nothing ? 1 : (1 + _tension_strain(cross_section, F, T_ref_K)))

    # Validate every factor before any placement, including the nominal connector
    # build. A nonpositive factor would reverse a signed straight or make material
    # coordinates undefined; report the authored segment and strain stage.
    # A rotator is rejected by the presence of the meta, like the joints, so a zero
    # value is rejected too. ΔT and F combine as 0·Π(mul) + Σ(add), so a `MetaMul` of
    # either key cannot change them; it is rejected by its presence, whatever its value.
    function _checked_factor(seg)
        seg isa RotatorSegment && _carries_strain_meta(seg) && throw(ArgumentError(
            "a rotator has no length to strain, so it cannot carry :T_K or :tension " *
            "meta."))
        for m in segment_meta(seg)
            m isa MetaMul && (m.symbol === :T_K || m.symbol === :tension) || continue
            throw(ArgumentError(
                "MetaMul(:$(m.symbol), …) has no effect: a temperature excursion and a " *
                "tension start from zero, which a factor leaves at zero. Author the " *
                "value with MetaAdd(:$(m.symbol), …)."))
        end
        ΔT = _segment_delta_T(seg)
        F = _segment_tension(seg)
        (ΔT === nothing && F === nothing) && return 1.0
        if F !== nothing
            σ = F / (π * r₁^2)
            σ <= _TENSION_PROOF_STRESS_Pa || throw(ArgumentError(
                ":tension $F N gives axial stress $σ Pa over the cladding, above the " *
                "$(_TENSION_PROOF_STRESS_Pa) Pa proof stress (ITU-T G.652)."))
        end
        τ = _τ(ΔT, F)
        @assert isfinite(τ) && τ > 0 "strain factor must be finite and positive; got $τ"
        return τ
    end
    strain_factors = [_build_stage(() -> _checked_factor(segments[k]), k, segments[k],
                                   :strain) for k in eachindex(segments)]

    # A connector has a fixed endpoint, so strain cannot scale a length field of it.
    # Every connector keeps its own glass instead: it holds the arc length F·L0 through
    # its expansion joint, F its strain factor (τ for a `jumpto!` with its own
    # `:T_K`/`:tension`, 1.0 for every other connector), with its twist rate divided by
    # F so its turns are conserved. L0 is the connector's length, joint at its nominal
    # angle, in one nominal build of `pb` — field meta applied, no strain
    # (`:T_K`/`:tension` are foreign to the geometry build). That unstrained fiber must
    # build too: a connector with no solution there, or whose joint does not fit at its
    # nominal angle, throws a `BuildSiteError` naming the connector at
    # `:placement_unstrained`, and the geometry in its cause is the unstrained one.
    # Upstream strain moves the connector's entry, and the joint angle absorbs it. A
    # zero-length lab connector has no joint, so L0 = 0, and upstream strain that opens a
    # gap to its lab point makes `build` throw.
    nominal = any(_is_connector, segments) ?
        _build_unstrained(pb, _nominal_connector_lengths(segments), nothing, stop) : nothing
    connector_lengths = Union{Nothing,Float64}[
        _is_connector(segments[k]) && k <= stop ?
            strain_factors[k] * Float64(arc_length(first(nominal).seg[k].segment)) :
            nothing
        for k in eachindex(segments)]

    # Scale segment `k` by its combined τ; a segment with neither `:T_K` nor `:tension`
    # passes through unchanged.
    function _scaled(k, seg)
        ΔT = _segment_delta_T(seg)
        F  = _segment_tension(seg)
        (ΔT === nothing && F === nothing) && return seg
        τ = strain_factors[k]
        seg isa JumpTo || return _scale_length_fields(seg, τ, segment_meta(seg))
        return JumpTo(seg.point; incoming_tangent = seg.incoming_tangent,
                      min_bend_radius = seg.min_bend_radius,
                      joint_angle = seg.joint_angle,
                      twist = _scale_inverse_twist_rate(seg.twist, τ), meta = seg.meta)
    end

    new_segments = AbstractPathSegment[
        _build_stage(() -> _scaled(k, segments[k]), k, segments[k], :strain)
        for k in eachindex(segments)]

    # Material spin is *not* rescaled here. `spin_rate` is frozen into the glass at
    # draw time, so the turns over each piece of glass are strain-invariant: τ obeys
    # the 1-form rule segment by segment, not on a path-wide average.
    # Keep the authored rate and the *per-segment* factors below so geometry
    # evaluates spin in material coordinates (see `spin_rate`).
    #
    # One factor per segment, 1:1 with the table rows: each segment's own `F`. A
    # connector takes its own factor too, which its joint realizes exactly at F·L0: its
    # material length is its nominal L0.
    return (_with_segments(pb, new_segments), strain_factors, connector_lengths, nominal)
end

_is_connector(seg) = seg isa Union{JumpTo,_LabFrameConnectorSpec}

# A joint at its nominal angle in every connector, for the unstrained build.
_nominal_connector_lengths(segments) =
    [_is_connector(seg) ? :nominal : nothing for seg in segments]

# Build the unstrained fiber's rows up to `stop`, after `placed` (see `_build_rows`). A
# connector that cannot be placed in it fails at `:placement_unstrained` instead of
# `:placement`, so the error says that the geometry in its cause is the unstrained
# fiber's and not that of the strained fiber the caller authored. Error attribution
# only: every exception propagates.
function _build_unstrained(pb::PathBuilder, connector_lengths, placed, stop::Int)
    try
        return _build_rows(pb, placed, stop; connector_lengths)
    catch e
        e isa BuildSiteError && e.stage === :placement || rethrow()
        throw(BuildSiteError(e.index, e.segment, :placement_unstrained, e.cause))
    end
end

# `pb` with its segments replaced, every other field kept.
_with_segments(pb::PathBuilder, segments) = PathBuilder(
    pb.start_point, pb.start_outgoing_tangent, segments,
    copy(pb.spin_run), copy(pb.spin_rates),
)

# The strained segments, their glass strain factors and the connector lengths go into
# one build, which fills the spin material columns from the factors.
function _build_perturbed(pb::PathBuilder, cross_section::FiberCrossSection, T_ref_K)
    resolved, factors, lengths, _ = _resolve_thermal_and_tension(pb, cross_section, T_ref_K)
    return _build_scalar(resolved; material_factors = factors, connector_lengths = lengths)
end

# `_build_perturbed` for a model's path. A terminal lab connector whose point is omitted
# is placed after the rows before it, at the point read from where they end
# (`_lab_prefix`), so the path is still built once.
function _build_model_path(pb::PathBuilder, cross_section::FiberCrossSection, T_ref_K)
    _omits_lab_point(pb) || return _build_perturbed(pb, cross_section, T_ref_K)
    (; point, resolved, factors, lengths, unstrained, strained) =
        _lab_prefix(pb, cross_section, T_ref_K)
    n = lastindex(pb.segments)
    if unstrained !== nothing
        unstrained_path, _ = _build_unstrained(_with_lab_point(pb, point),
                                               _nominal_connector_lengths(pb.segments),
                                               unstrained, n)
        lengths[n] = factors[n] * Float64(arc_length(unstrained_path.seg[n].segment))
    end
    _require_connector_lengths(resolved.segments, lengths,
                               (length(first(strained).seg) + 1):n)
    path, _ = _build_rows(_with_lab_point(resolved, point), strained, n;
                          material_factors = factors, connector_lengths = lengths)
    return path
end

# Under strain every connector holds its length through its joint, so the rows a
# resumed strained build places carry a length on every connector; one left `nothing`
# would build without its joint. `lengths === nothing` states that nothing is strained.
function _require_connector_lengths(segments, lengths, rows)
    lengths === nothing && return nothing
    for k in rows
        _is_connector(segments[k]) && lengths[k] === nothing && throw(ArgumentError(
            "Fiber: $(segment_label(segments[k], k)) reaches placement under strain " *
            "without the length its joint holds"))
    end
    return nothing
end

# Whether `pb` ends in a lab connector whose point is omitted.
_omits_lab_point(pb::PathBuilder) = !isempty(pb.segments) &&
    last(pb.segments) isa _LabFrameConnectorSpec && isnothing(last(pb.segments).point)

# `pb` realized up to its terminal lab connector, whose omitted point lies
# LAB_OFFSET_DEFAULT beyond where those rows end: the point; the strained builder, factors
# and connector lengths; and the strained rows and, under strain, the unstrained rows,
# each with the state to resume it from. An omitted point exists only on a physical path,
# whose rows meet the bend-radius floor before a connector is resolved from them.
function _lab_prefix(pb::PathBuilder, cross_section::FiberCrossSection, T_ref_K)
    stop = lastindex(pb.segments) - 1
    resolved, factors, lengths, unstrained =
        _resolve_thermal_and_tension(pb, cross_section, T_ref_K; stop)
    strained = _build_rows(resolved, nothing, stop; material_factors = factors,
                           connector_lengths = lengths)
    before = first(strained)
    endpoint = if isempty(before.seg)
        collect(pb.start_point)
    else
        _validate_physical_bend_radius(before)
        position(before, Float64(arc_length(before)))
    end
    point = Tuple(endpoint .+ LAB_OFFSET_DEFAULT)
    return (; point, resolved, factors, lengths, unstrained, strained)
end

# `pb` with its terminal lab connector's omitted point set to `point`; `pb` itself for
# `point === nothing`.
function _with_lab_point(pb::PathBuilder, point)
    point === nothing && return pb
    own = last(pb.segments)
    segments = copy(pb.segments)
    segments[end] = _LabFrameConnectorSpec(own.min_bend_radius, own.twist; point,
                                           joint_angle = own.joint_angle, meta = own.meta)
    return _with_segments(pb, segments)
end

"""
    Fiber(pb::PathBuilder; cross_section, T_ref_K=FIBER_T_REF_K_DEFAULT) -> Fiber

Build a fiber from the authored path `pb`, applying perturbation meta during the build.

Thermal `:T_K` annotations are resolved here using
`α_lin = cte(cross_section.cladding_material, T_ref_K)` — each thermal segment's
length-dimensioned fields are scaled by `1 + α_lin·ΔT`. Field-level `MetaAdd`/`MetaMul`
are then applied by the geometry build.

When any segment carries `:T_K` or `:tension` meta, whatever its value, every `jumpto!`
and `labframe!` connector has an expansion joint. Each connector keeps its own glass:
its joint opens or closes so that its arc length is its length in the unstrained fiber,
with every joint at its `joint_angle`, times its own strain factor, while it still lands
at its fixed target. That factor is `τ` for a `jumpto!` carrying its own `:T_K` or
`:tension`, and 1 for every other connector, so a connector without strain of its own
keeps its unstrained length while strained segments before it move its start. A joint
that cannot reach its length throws a `BuildSiteError` whose `cause` is a
[`ConnectorJointError`](@ref).

Every connector's unstrained length is read from the unstrained fiber, so that fiber
must build too. A connector that has no solution there, or whose joint does not fit at
its nominal angle, throws a `BuildSiteError` naming the connector, with `stage`
`:placement_unstrained`. The geometry in its `cause` (a
[`ConnectorInfeasibleError`](@ref) or a [`ConnectorJointError`](@ref)) is the unstrained
one.

Per-segment axial tension `:tension` (absolute Newtons, e.g.
`MetaAdd(:tension, 0.5)`) is interpreted here too and plays a dual
role exactly like `:T_K`: it elongates the segment by `(1 + ε)` with the axial
strain `ε = F / (π·r_cladding²·Ē)` that core and cladding share, `Ē` their
area-weighted Young's modulus at `T_ref_K` (see [`n_shift_tension_axial`](@ref)),
*and* it sets the segment's axial-tension
photoelastic birefringence (a linear birefringence on the bend eigen-axis, so it
is zero on a straight segment; recovered downstream via `tension(f, s)`). Thermal
and tension length scalings compose multiplicatively. A `jumpto!` connector carrying
`:tension` elongates the same way. The `:tension` meta is left on the
segment for on-demand recovery, as `:T_K` is. A segment whose axial stress
`F / (π·r_cladding²)` exceeds the 0.69 GPa minimum proof stress of ITU-T G.652
[bibkey:international2024a](@cite), ≈ 8.5 N on a 125 µm cladding, throws a
`BuildSiteError`.

`:T_K` and `:tension` are authored with `MetaAdd` only. A temperature excursion and a
tension start from zero, which a factor cannot change, so a `MetaMul(:T_K, …)` or
`MetaMul(:tension, …)` on a segment throws a `BuildSiteError` naming that segment,
whatever the factor's value.
"""
function Fiber(pb::PathBuilder; cross_section::FiberCrossSection,
               T_ref_K = FIBER_T_REF_K_DEFAULT)
    T_ref_K = _validate_T_ref_K(T_ref_K)
    _assert_scalar_fiber_inputs(vcat(
        _mcm_particle_sites(pb, "path"),
        _mcm_particle_sites(cross_section, "cross_section")))
    return _fiber_scalar(pb, cross_section, T_ref_K)
end

# `Fiber(pb; cross_section, T_ref_K)` for a builder already known to hold no `Particles`.
function _fiber_scalar(pb::PathBuilder, cross_section::FiberCrossSection, T_ref_K)
    built = _build_perturbed(pb, cross_section, T_ref_K)
    return Fiber(built; cross_section = cross_section, T_ref_K = T_ref_K)
end

fiber_path(f::Fiber) = f.path

"""
    temperature(f::Fiber, s) -> T

Temperature (K) at fiber arc length `s`, derived on demand: `T_ref_K + ΔT`,
where `ΔT` is the `:T_K` excursion carried by the segment containing `s`
(located via `local_segment(f.path, s)`). A fiber with no `:T_K` returns
`T_ref_K` everywhere — `meta_combine(0.0, seg, :T_K)` collapses to `0.0` when the
segment carries none, so no sentinel is needed. The cross-section birefringences
are evaluated at this temperature (asymmetric thermal stress ∝ `|T_soft − T|`,
and the indices shift with `T`), so a `:T_K` segment's optical response — not
only its length — reflects the excursion. `ΔT` may be `Particles`; the returned
value carries it into the MCM-safe cross-section `T_K` slot. Sibling of
`curvature(f, s)`: no thermal state is stored on `Fiber`.
"""
function temperature(f::Fiber, s::Real)
    return f.T_ref_K + meta_combine(0.0, local_segment(f.path, s), :T_K)
end

"""
    tension(f::Fiber, s) -> F

Axial tension (N) at fiber arc length `s`, derived on demand from the `:tension`
meta carried by the segment containing `s` (via `local_segment(f.path, s)`); `0`
where none is present — `meta_combine(0.0, seg, :tension)` collapses to `0.0` when
the segment carries none, so no sentinel is needed. May be `Particles`. Sibling of
`temperature(f, s)` — no tension state is stored on `Fiber`.
"""
tension(f::Fiber, s::Real) = meta_combine(0.0, local_segment(f.path, s), :tension)

# ----------------------------
# Generator K(s) and Curvature Kω(s)
# ----------------------------

zero_generator() = zero(SMatrix{2,2,ComplexF64,4})

"""
    linear_birefringence_generator(Δβ, c2φ, s2φ) -> 2×2 matrix

Local Jones generator for a linear retarder with retardance per unit length
`Δβ` and eigen-axes oriented at angle `φ` in the propagation frame, encoded
via `c2φ = cos(2φ)` and `s2φ = sin(2φ)`. Traceless, anti-Hermitian times `i`.
A static 2×2 (`SMatrix`), like every generator term.
Used by the core-ellipticity and axial-tension terms.

`Δβ` is signed: `Δβ > 0` makes the axis at `φ` slow. Sign conventions:
[`Bifrost.FiberPath`](@ref).
"""
linear_birefringence_generator(Δβ, c2φ, s2φ) = @SMatrix [
     0.5im * Δβ * c2φ    0.5im * Δβ * s2φ
     0.5im * Δβ * s2φ   -0.5im * Δβ * c2φ
]

# Same generator from the two Cartesian components of the linear birefringence,
# `Δβ_c2φ = Δβ·cos2φ` and `Δβ_s2φ = Δβ·sin2φ`, for a caller that already holds
# the products. The bend term does: its magnitude carries a factor κ² that
# cancels the κ² normalizing the bend-axis double-angle pair, so the products
# are polynomial in the curvature components even though the double-angle pair
# alone is a ratio — undefined at κ = 0 (see `_bend_term_local`). Kept as its
# own matrix literal rather than routed through the three-argument form, so
# that form's arithmetic — and every stored value that depends on it — is
# untouched.
_linear_birefringence_generator_components(Δβ_c2φ, Δβ_s2φ) = @SMatrix [
     0.5im * Δβ_c2φ    0.5im * Δβ_s2φ
     0.5im * Δβ_s2φ   -0.5im * Δβ_c2φ
]

"""
    circular_birefringence_generator(Δβc) -> 2×2 matrix

Local Jones generator for circular birefringence (optical activity) with
rotation rate `Δβc`. Real antisymmetric — a pure SO(2) rotation generator.
Used by the mechanical-twist generator.

`Δβc = β_LC − β_RC` is signed (sign conventions:
[`Bifrost.FiberPath`](@ref)). A positive `Δβc` (left-circular slower) rotates the
axes clockwise (`e1 → −e2`, r-rotatory) at rate `Δβc/2` per unit length. A
right-handed mechanical twist gives `Δβc < 0`, hence the l-rotatory rotation that
follows the twist [bibkey:ulrich1979a](@cite).
"""
circular_birefringence_generator(Δβc) = @SMatrix [
     zero(Δβc)    0.5 * Δβc
    -0.5 * Δβc    zero(Δβc)
]

"""
    fiber_breakpoints(fiber) -> Vector{Float64}

Return the arc-length breakpoints, in meters, that the propagator never steps across:
the segment-table edges ([`breakpoints`](@ref)), the joints inside every resolved
connector, where its curvature jumps, and every segment's
[`breakpoints_resolution`](@ref), such as the points around a catenary's vertex. On a
fiber built from a `PathModel` they also include every segment's
[`breakpoints_interior`](@ref) and the quarter-period points of its sinusoidal spin. A
quarter-period point within a millionth of a quarter period of a segment edge or an
interior breakpoint of its segment is left out, since that breakpoint already bounds the
step there.
"""
fiber_breakpoints(f::Fiber) = f._physical_path ?
    _physical_feature_breakpoints(f.path, f._features) : _legacy_breakpoints(f.path)

# The interior features a fiber built from a `PathBuilder` honors: every segment's
# resolution limits, and of the discontinuities, a resolved connector's joints alone.
_legacy_breakpoints_interior(seg::AbstractPathSegment) = breakpoints_resolution(seg)
_legacy_breakpoints_interior(seg::_ArcConnector) =
    vcat(breakpoints_interior(seg), breakpoints_resolution(seg))

function _legacy_breakpoints(path::Path)
    points = breakpoints(path)
    interior = [path.u0[c] + s for c in eachindex(path.seg)
                for s in _legacy_breakpoints_interior(path.seg[c].segment)]
    isempty(interior) && return points
    return sort!(unique!(append!(points, interior)))
end

# ----------------------------
# Rotators: lumped Jones factors at breakpoints
# ----------------------------
#
# A `RotatorSegment` row has zero length, so it never enters `K(s)`: its Jones matrix is a
# factor applied at the row's entry coordinate `u0[c]`. That coordinate is a breakpoint,
# since the finite rows on either side share it as an edge and the breakpoints are read
# from the same table, so the keys below are exact, not nearly equal.

# The rotator rows of `p` grouped by entry coordinate, in table order: `u => [c, …]`.
function _rotator_sites(p::Path)
    sites = Pair{Float64, Vector{Int}}[]
    for c in eachindex(p.seg)
        p.seg[c].segment isa RotatorSegment || continue
        if !isempty(sites) && last(sites).first == p.u0[c]
            push!(last(sites).second, c)
        else
            push!(sites, p.u0[c] => [c])
        end
    end
    return sites
end

"""
    _RotatorJumps(u, R)

The rotator factors past the fiber entry, keyed by breakpoint: `R[k]` multiplies the
state on reaching `u[k]`. `u` is sorted, so `haskey` and `getindex` find a breakpoint by
bisection.
"""
struct _RotatorJumps{T}
    u::Vector{Float64}
    R::Vector{T}
end

function Base.haskey(jumps::_RotatorJumps, b::Real)
    k = searchsortedfirst(jumps.u, b)
    return k <= length(jumps.u) && jumps.u[k] == b
end

function Base.getindex(jumps::_RotatorJumps, b::Real)
    haskey(jumps, b) || throw(KeyError(b))
    return jumps.R[searchsortedfirst(jumps.u, b)]
end

# Two rotator factors composed, `A` acting after `B`: static 2×2s, or lanes of them.
_compose_rotators(A::AbstractMatrix, B::AbstractMatrix) = _mul22(A, B)
_compose_rotators(A::_Lanes, B::_Lanes) = _Lanes(map(_mul22, A.v, B.v))

# Rows read through a row table, so each arrives concretely typed: whether row `ps` is a
# rotator, and its Jones matrix as a static 2×2.
_row_is_rotator(ps::PlacedSegment) = ps.segment isa RotatorSegment
_row_rotator(ps::PlacedSegment{<:RotatorSegment}) =
    SMatrix{2,2}(_rotator_matrix(ps.segment))

# The rotators of `p` as the fiber-frame solvers take lumped elements, in one pass over
# the rows of `p`'s row table `rows`: a site's factor composes the rotators at its entry
# coordinate in table order, a later row on the left, and `factor(c)` is rotator row `c`'s
# matrix. `J0` is the factor at the fiber entry, which no interval ends at (the identity
# when none acts there), and `jumps` holds the others, each at a breakpoint of `breaks`.
function _rotator_solver_inputs(p::Path, rows::_RowTable, breaks, factor::F) where {F}
    J0 = one(SMatrix{2,2,ComplexF64,4})
    is_rotator(c) = _with_row(_row_is_rotator, rows, c)
    first_row = findfirst(is_rotator, eachindex(p.seg))
    first_row === nothing &&
        return (; J0, jumps = _RotatorJumps(Float64[], SMatrix{2,2,ComplexF64,4}[]))
    u, rows_at, R = [p.u0[first_row]], [first_row], [factor(first_row)]
    for c in (first_row + 1):lastindex(p.seg)
        is_rotator(c) || continue
        if p.u0[c] == last(u)
            R[end] = _compose_rotators(factor(c), R[end])
        else
            push!(u, p.u0[c])
            push!(rows_at, c)
            push!(R, factor(c))
        end
    end
    for k in eachindex(u)
        insorted(u[k], breaks) || throw(ArgumentError(
            "rotator: segment-table row $(rows_at[k]) sits at u = $(u[k]), which is not " *
            "a breakpoint of the solver grid; its Jones factor has nowhere to act."))
    end
    u[1] == first(breaks) || return (; J0, jumps = _RotatorJumps(u, R))
    return (; J0 = R[1], jumps = _RotatorJumps(u[2:end], R[2:end]))
end

"""
    _fiber_rotators(f, breaks = fiber_breakpoints(f)) -> (J0 = …, jumps = …)

The Jones factors of `f`'s rotators (see [`rotator!`](@ref)) as `_propagate_fiber_frame`
takes lumped elements, as static 2×2s: `jumps[u]` acts, in the transported frame, on
reaching the breakpoint `u` of `breaks`, and `J0` is the factor at the fiber entry (the
identity when no rotator sits there). Wavelength-independent.
"""
function _fiber_rotators(f::Fiber, breaks = fiber_breakpoints(f))
    rows = f._rows::_RowTable
    return _rotator_solver_inputs(f.path, rows, breaks,
                                  c -> _with_row(_row_rotator, rows, c))
end

# ----------------------------
# Generator dispatch on cross-section type
# ----------------------------
#
# The cross-section layer selects the local physics: `generator_K(f, xs, λ_m)`
# dispatches on `typeof(xs)`. The 2-argument forms are convenience wrappers that
# dispatch on `f.cross_section`, so callers may write `generator_K(fiber, λ_m)`.

# Generic fallbacks — a concrete cross-section type must provide the assembly.
generator_K(f::Fiber, xs::FiberCrossSection, λ_m::Real) =
    error("generator_K not implemented for $(typeof(f)) and $(typeof(xs))")
generator_Kω(f::Fiber, xs::FiberCrossSection, λ_m::Real) =
    error("generator_Kω not implemented for $(typeof(f)) and $(typeof(xs))")

"""
    generator_K(fiber, λ_m) -> (s -> 2×2 ComplexF64)

Return a closure that evaluates the local Jones generator `K(s)` at the given
operating wavelength `λ_m` (metres), dispatching on the fiber's cross section.
Temperature is `fiber.T_ref_K`.
"""
generator_K(f::Fiber, λ_m::Real) = generator_K(f, f.cross_section, λ_m)

"""
    generator_Kω(fiber, λ_m) -> (s -> 2×2 ComplexF64)

Frequency-derivative counterpart of `generator_K`.
"""
generator_Kω(f::Fiber, λ_m::Real) = generator_Kω(f, f.cross_section, λ_m)

# ----------------------------
# Segment-local generator terms (reference-coordinate propagation)
# ----------------------------
#
# These evaluate each birefringence mechanism at the *physical* local arc length `sl`
# inside row `c` of the path's segment table (see `Path`), using segment-local
# geometry queries instead of routing a global arc length. On a built path the row
# width `L0[c]` is the segment's physical arc length, so `sl = u - u0[c]` and the
# summed terms are the physical generator directly. Length-changing meta
# (`:T_K`, `:tension`) is already baked into the geometry at build (it scales the
# segment length fields), so no per-row stretch is applied here; the per-lane
# change of variables lives in `fiber-ensemble.jl`.
#
# The nominal grid those rows tile (`u0`, `L0`, hence `L_ref = Σ L0`) is the arc
# length of the build of `_nominal_realization` — see `fiber-model.jl`.

# Segment temperature (constant over the segment), recovered from `:T_K` meta.
_segment_temperature(f::Fiber, seg) =
    f.T_ref_K + meta_combine(0.0, seg, :T_K)

# Per-row (λ, T) brackets of one generator closure. λ is fixed for the closure and
# the temperature is constant over a segment (`_segment_temperature` takes no
# position), so the cross-section factors that depend on (λ, T) alone are evaluated
# once per segment-table row when the closure is built — by the same calls, so they
# are the values a per-evaluation call returns — and the terms apply the
# position-dependent geometry (curvature, axis angle, spin and twist phase) on every
# evaluation. A bracket is a factor, never a finished Δβ that carries geometry.
# `ω = true` selects the `∂ω` brackets of `Kω`.
#
# - `T`: the row's temperature.
# - `bend`: the bending coefficient `C` of `Δβ_b = C·κ²`, or its `∂ω`; `nothing` on a
#   straight row, which has no bend term.
# - `linear`: core-ellipticity plus asymmetric-thermal-stress `Δβ`, or its `∂ω`;
#   `nothing` for a circular core, which has no such term.
# - `tension`: the row's axial tension in newtons, `0.0` where the row carries none.
function _generator_brackets(f::Fiber, xs::StepIndexCrossSection, λ_m::Real, ω::Bool)
    p = f.path
    T = [_segment_temperature(f, ps.segment) for ps in p.seg]
    bend = map(eachindex(p.seg)) do c
        _segment_is_straight(p.seg[c].segment) && return nothing
        C, C_dω = _birefringence_bending_coefficient(xs, λ_m, T[c])
        return ω ? C_dω : C
    end
    linear = _cross_section_is_circular(xs) ? nothing : map(eachindex(p.seg)) do c
        ω ? birefringence_core_noncircularity_dω(xs, λ_m, T[c]) +
            birefringence_thermal_stress_asymmetric_dω(xs, λ_m, T[c]) :
            birefringence_core_noncircularity(xs, λ_m, T[c]) +
            birefringence_thermal_stress_asymmetric(xs, λ_m, T[c])
    end
    tension = [meta_combine(0.0, ps.segment, :tension) for ps in p.seg]
    return (; T, bend, linear, tension)
end

# Row `c` of a bracket column, which is `nothing` throughout when the term is absent.
_bracket(column, c) = column[c]
_bracket(::Nothing, c) = nothing

# The generators summed over the terms of row `c`, whose placed segment is `ps`.
# The closures below reach it through `_with_row`, so `ps` arrives concretely typed,
# with no dynamic dispatch on the row's segment type. A Fiber is scalar (geometry is
# scalar-only; MCM lanes are scalarized), so the sum is ComplexF64; asserting it gives
# every segment type's row the same inferred result, which keeps the dispatch over
# rows, and the solver, inferred.
function _generator_K_row(ps::PlacedSegment, xs::StepIndexCrossSection, p::Path,
                          c::Integer, sl, λ_m::Real, b)
    M = _bend_term_local(ps, sl, b.bend[c]) +
        _twist_term_local(xs, ps, sl, λ_m, b.T[c]) +
        _ellipticity_term_local(xs, p, c, ps, sl, _bracket(b.linear, c)) +
        _tension_term_local(xs, ps, sl, λ_m, b.T[c], b.tension[c])
    return M::SMatrix{2,2,ComplexF64,4}
end

function _generator_Kω_row(ps::PlacedSegment, xs::StepIndexCrossSection, p::Path,
                           c::Integer, sl, λ_m::Real, b)
    M = _bend_term_local(ps, sl, b.bend[c]) +
        _twist_term_local_ω(xs, ps, sl, λ_m, b.T[c]) +
        _ellipticity_term_local(xs, p, c, ps, sl, _bracket(b.linear, c)) +
        _tension_term_local_ω(xs, ps, sl, λ_m, b.T[c], b.tension[c])
    return M::SMatrix{2,2,ComplexF64,4}
end

# The `_*_term_local` family evaluates each birefringence mechanism at the
# physical local arc length `sl` inside row `c` of the path's segment table.
# `ps` is that row's placed segment, whose stored entry frame is the path's
# transported frame. On a built path `sl = u - u0[c]`, so the
# summed terms are the physical generator directly. The bend and
# ellipticity terms serve `K` and `Kω` alike: the row's bracket they are handed is
# the value or its `∂ω`, and the geometry is the same.

# Bend birefringence, formed from the curvature components directly.
# The magnitude is Δβ_b = C·κ² and the bend-axis double-angle pair is
# ((k_x²−k_y²)/κ², 2k_xk_y/κ²) — the curvature vector is transverse to the
# tangent, so k_x² + k_y² = κ² identically. The κ² therefore cancels:
#
#     Δβ_b·cos2φ = C·(k_x² − k_y²)        Δβ_b·sin2φ = C·2k_xk_y
#
# which is polynomial in (k_x, k_y): no division, no `Inf` radius sentinel,
# exactly zero where the path is straight, and finite at the inflection of a
# connector, where κ = 0 with the bend axis still turning and the divided form
# would give 0/0.
function _bend_term_local(ps::PlacedSegment, sl, C)
    # Optimization only — the form below is already exact at κ = 0. Skipping a
    # segment whose curvature is identically zero *by type* avoids the
    # transported-frame work without branching on a differentiable value.
    _segment_is_straight(ps.segment) && return zero_generator()
    kx, ky = _bend_axis_vector_at(ps, sl)
    return _linear_birefringence_generator_components(
        C * (kx * kx - ky * ky), C * (2 * kx * ky))
end

# Mechanical twist supplies only the circular photoelastic response. The geometric
# rotation of material axes is the twist phase in `_ellipticity_term_local`, where it
# rotates the intrinsic linear birefringence axes. Do not also add a geometric circular
# twist generator.
function _twist_term_local(xs::StepIndexCrossSection, ps::PlacedSegment, sl, λ_m::Real,
                           T)
    τm = twist_rate(ps.segment, sl)
    _mcm_iszero_all(τm) && return zero_generator()
    Δβc = photoelastic_response_to_twist_birefringence(
        xs, λ_m, T; twist_rate_rad_per_m = τm)
    return circular_birefringence_generator(Δβc)
end

# Core ellipticity and asymmetric thermal stress share the ellipse eigen-axes, so the
# `linear` bracket holds their *signed* sum. Both are positive (major axis slow) for a
# Ge-doped core, but the sum can pass through zero for a material that puts them in
# opposition.
function _ellipticity_term_local(xs::StepIndexCrossSection, p::Path, c::Integer,
                                 ps::PlacedSegment, sl, Δβ)
    _cross_section_is_circular(xs) && return zero_generator()
    φ = xs.ellipticity_axis_angle +
        _path_spin_phase(p, c, sl) + _path_twist_phase(p, c, ps, sl)
    return linear_birefringence_generator(Δβ, cos(2 * φ), sin(2 * φ))
end

# Axial tension shares the bend eigen-axis, but its magnitude is Δβ ∝ κ·F —
# *one* power of curvature, so only half the κ² normalizing the double-angle
# pair cancels and the magnitude keeps a genuine |κ|.
# Recovering it needs κ = sqrt(k2), whose slope is unbounded at zero, so the
# κ = 0 guard stays: tension birefringence is linear in curvature *magnitude*
# and has no two-sided derivative there. That is physics, not a parametrization
# artifact — unlike the bend term's guard, which the restructure above removed.
function _tension_term_local(xs::StepIndexCrossSection, ps::PlacedSegment, sl,
                             λ_m::Real, T, F)
    seg = ps.segment
    _segment_is_straight(seg) && return zero_generator()
    _mcm_iszero_all(F) && return zero_generator()
    kx, ky = _bend_axis_vector_at(ps, sl)
    k2 = kx * kx + ky * ky
    _mcm_iszero_all(k2) && return zero_generator()  # inflection: |κ| has no slope
    κ = sqrt(k2)
    Δβ = birefringence_tension_axial(xs, λ_m, T;
                                     bend_curvature_per_m = κ, axial_tension_N = F)
    return linear_birefringence_generator(Δβ, (kx * kx - ky * ky) / k2,
                                          2 * kx * ky / k2)
end

function _twist_term_local_ω(xs::StepIndexCrossSection, ps::PlacedSegment, sl,
                             λ_m::Real, T)
    τm = twist_rate(ps.segment, sl)
    _mcm_iszero_all(τm) && return zero_generator()
    Δβcω = photoelastic_response_to_twist_birefringence_dω(
        xs, λ_m, T; twist_rate_rad_per_m = τm)
    return circular_birefringence_generator(Δβcω)
end

function _tension_term_local_ω(xs::StepIndexCrossSection, ps::PlacedSegment, sl,
                               λ_m::Real, T, F)
    seg = ps.segment
    _segment_is_straight(seg) && return zero_generator()
    _mcm_iszero_all(F) && return zero_generator()
    kx, ky = _bend_axis_vector_at(ps, sl)
    k2 = kx * kx + ky * ky
    _mcm_iszero_all(k2) && return zero_generator()
    κ = sqrt(k2)
    Δβω = birefringence_tension_axial_dω(xs, λ_m, T;
                                         bend_curvature_per_m = κ,
                                         axial_tension_N = F)
    return linear_birefringence_generator(Δβω, (kx * kx - ky * ky) / k2,
                                          2 * kx * ky / k2)
end

# Scalar common-mode term — the polarization-averaged β_mean the traceless terms
# above drop. A sibling of the `_*_term_local` family (same `(f, p, c, sl, λ_m)`
# signature, same segment-local queries), it carries the trace that the SU(2)
# generator cannot. `sl` is the physical local arc length; this returns the unscaled
# β_mean (rad/m).
_common_mode_term_local(f::Fiber, p::Path, c::Integer, sl, λ_m::Real) =
    _common_mode_term(f, p.seg[c].segment, curvature(p.seg[c].segment, sl), λ_m)

# β_mean (rad/m) on segment `seg` at bend curvature κ (1/m). Temperature and tension are
# per segment; only the bend-stress term depends on where along the segment.
function _common_mode_term(f::Fiber, seg::AbstractPathSegment, κ, λ_m::Real)
    xs = f.cross_section
    T = _segment_temperature(f, seg)
    # The unloaded index (draw stress included) plus any tension shift, then a single
    # k₀ converts the index to a propagation constant (rad/m).
    n = n_phase_total(xs, λ_m, T)
    F = meta_combine(0.0, seg, :tension)
    _mcm_iszero_all(F) ||
        (n += n_shift_tension_axial(xs, λ_m, T; axial_tension_N = F))
    β = (2π / λ_m) * n
    # The bend-stress term is already a 1/m β-shift (it scales as k₀³).
    _mcm_iszero_all(κ) ||
        (β += β_shift_stress_bend(xs, λ_m, T; bend_curvature_per_m = κ))
    return β
end

# ∫ β_mean ds over one row of physical length L0 (rad). On a segment of constant
# curvature β_mean is constant, and one sample is exact.
_common_mode_row_phase(f::Fiber, seg::Union{StraightSegment,BendSegment,HelixSegment},
                       L0, λ_m::Real) =
    _common_mode_term(f, seg, curvature(seg, L0 / 2), λ_m) * L0

# Along a connector or a catenary only κ varies, and the bend-stress shift is C·κ², so
# ∫ β_mean ds = β_mean(κ_rms)·L0 exactly, with κ_rms² = ∫κ² ds / L0. This holds only while
# `β_shift_stress_bend` is homogeneous of degree 2 in κ; test_phase_delay.jl checks that.
function _common_mode_row_phase(f::Fiber, seg::Union{CatenarySegment,_ArcConnector},
                                L0, λ_m::Real)
    κ_rms = sqrt(_curvature_squared_integral(seg) / L0)
    return _common_mode_term(f, seg, κ_rms, λ_m) * L0
end

# ----------------------------
# Step-index fiber generators
# ----------------------------

"""
    generator_K(fiber, xs::StepIndexCrossSection, λ_m) -> (u -> 2×2 matrix)

Assemble the step-index local Jones generator as a closure of the *reference*
(nominal) arc length `u`. Each authored segment is propagated in its own fixed
reference interval `[u0, u0+L0]`; the closure maps `u` to the physical local
position `sl = u - u0` and evaluates the bend, twist, ellipticity, and tension
terms there. On a built path `L0` is the segment's physical arc length, so `u`
coincides with physical arc length and the generator is returned directly;
length-changing meta (`:T_K`, `:tension`) is already in the built geometry.
The reference grid is [`fiber_breakpoints`](@ref), so the
propagator's interval decomposition is unchanged.
"""
function generator_K(f::Fiber, xs::StepIndexCrossSection, λ_m::Real)
    p = f.path
    b = _generator_brackets(f, xs, λ_m, false)
    rows = f._rows::_RowTable
    return function (u::Real)
        c = _route_cell_index(p, u)
        sl = _path_local_s(p, c, u)
        return _with_row(_generator_K_row, rows, c, xs, p, c, sl, λ_m, b)
    end
end

"""
    generator_Kω(fiber, xs::StepIndexCrossSection, λ_m) -> (u -> 2×2 matrix)

Angular-frequency-derivative counterpart of [`generator_K`](@ref): the same
segment-local reference-coordinate evaluation, assembling the
`∂ω` of each birefringence term.
"""
function generator_Kω(f::Fiber, xs::StepIndexCrossSection, λ_m::Real)
    p = f.path
    b = _generator_brackets(f, xs, λ_m, true)
    rows = f._rows::_RowTable
    return function (u::Real)
        c = _route_cell_index(p, u)
        sl = _path_local_s(p, c, u)
        return _with_row(_generator_Kω_row, rows, c, xs, p, c, sl, λ_m, b)
    end
end

# ----------------------------
# Common-mode (polarization-averaged) index shift
# ----------------------------
#
# Scalar δβ_common added to the unperturbed β₀ = k₀·n_phase_eff by
# `common_mode_phase`. These mechanisms raise both polarization modes equally,
# so — unlike the bend/twist/ellipticity/tension birefringences — they never
# enter the traceless SU(2) generator K(s) (preserving the lossless invariant)
# and leave the differential phase and DGD unchanged.

"""
    β_shift_common_mode(fiber, s, λ_m)

The return value is the polarization-averaged propagation-constant shift (rad/m)
at arc length `s`, added to the unperturbed `β₀ = k₀·n_phase_eff` by
[`common_mode_phase`].

Sums the active isotropic photoelastic mechanisms. The axisymmetric frozen draw
stress ([`n_shift_stress_thermal`], present whenever the core and cladding
thermal-expansion coefficients differ) and any applied axial tension
([`n_shift_tension_axial`]) are dimensionless index shifts `δn`, accumulated and
converted to a propagation-constant shift by the single `k₀ = 2π/λ_m` factor
applied here; the bend-stress shift on curved segments ([`β_shift_stress_bend`])
is already a 1/m shift and is added directly. Temperature is `temperature(f, s)`,
the bend curvature is `curvature(f.path, s)`, and tension is `tension(f, s)`; the
bend and tension terms are skipped where the segment is straight or untensioned.
Pure arithmetic, so it lifts through MCM `Particles` when its inputs are.
"""
β_shift_common_mode(f::Fiber, s::Real, λ_m::Real) =
    β_shift_common_mode(f, f.cross_section, s, λ_m)

function β_shift_common_mode(f::Fiber, xs::StepIndexCrossSection, s::Real, λ_m::Real)
    T = temperature(f, s)
    # Dimensionless index shifts (δn) accumulate first, then a single k₀ converts
    # the sum to a propagation-constant shift (rad/m).
    n_shift_accumulator = n_shift_stress_thermal(xs, λ_m, T)
    F = tension(f, s)
    _mcm_iszero_all(F) ||
        (n_shift_accumulator += n_shift_tension_axial(xs, λ_m, T; axial_tension_N = F))
    δβ_common = (2π / λ_m) * n_shift_accumulator
    # The bend-stress term is already a 1/m β-shift (it scales as k₀³), so it is
    # added after the k₀ conversion rather than through the index accumulator.
    κ = curvature(f.path, s)
    _mcm_iszero_all(κ) ||
        (δβ_common += β_shift_stress_bend(xs, λ_m, T; bend_curvature_per_m = κ))
    return δβ_common
end

"""
    common_mode_phase(fiber; λ_m)

Accumulate the common-mode (polarization-averaged) optical phase
`∫₀ᴸ β_mean(s) ds` in radians along `fiber` at operating wavelength `λ_m`
(metres).

`β_mean(s)` is the polarization-averaged propagation constant the traceless Jones
generators drop: `k₀·n_phase_total(cross_section, λ_m, T(s))`, the LP₀₁ mode with
its frozen axisymmetric draw stress, plus the load shifts (bend stress and any applied
axial tension). Equivalently `β₀ + β_shift_common_mode` with
`β₀ = propagation_constant = k₀·n_phase_eff` (see [`β_shift_common_mode`]). The
common-mode shift raises both modes equally, so it stays out of the differential
generator and leaves the DGD untouched.

The integral runs over the same segment-table rows the differential generator
uses, [`generator_K`](@ref), each over its physical arc length `L0` on a built path;
zero-length rows add nothing. Length-changing meta (`:T_K` thermal expansion,
`:tension` elongation) scales the segment length fields at build, so it is already in
`L0` and enters the optical path length exactly and **per particle** under MCM — the
per-particle physical-length fluctuation flows into the spread of `Φ` (and of the
transit time `τ = Φ/ω`), matching the differential path.

Temperature and tension are constant over a segment, so `β_mean` varies along a row
only through the bend-stress shift, which is proportional to the square of the
curvature `κ`. On straight, constant-radius bend, and helix segments `κ` is constant,
and a row contributes `β_mean·L0`. On a connector or a catenary `κ` varies, and a row
contributes `β_mean` at the root-mean-square curvature times `L0`, which is the exact
integral. The mean square comes from the closed form of ``\\int \\kappa^2 \\, ds``:
the sum of `θ/R` over a connector's arcs, and an arctangent form for a catenary. The
product and sum are ordinary arithmetic (no scalar coercions
or comparisons), so the return value lifts through MCM `Particles` when its inputs are.
For a sampled physical fiber, the returned `Particles` contains one phase per retained
sample in the fiber's sample order.
"""
function common_mode_phase(f::Fiber; λ_m::Real)
    samples = getfield(f, :_samples)
    if samples !== nothing
        _validate_retained_fiber(f)
        return Particles([common_mode_phase(sample; λ_m) for sample in samples])
    end
    p = f.path
    Φ = 0.0
    for c in eachindex(p.seg)
        L0 = p.L0[c]
        L0 > 0.0 || continue                         # zero-length rows add no phase
        Φ += _common_mode_row_phase(f, p.seg[c].segment, L0, λ_m)
    end
    return Φ
end

# ----------------------------
# Fiber diagnostics for plotting
# ----------------------------

function bend_geometry(f::Fiber, s::Real)
    curv = curvature_in_bishop_frame(f.path, s)
    kx = curv.kx
    ky = curv.ky
    k2 = kx * kx + ky * ky
    if k2 == 0.0
        return (Rb = Inf, theta_b = 0.0, kx = 0.0, ky = 0.0, k2 = 0.0)
    end

    return (Rb = inv(sqrt(k2)), theta_b = atan(ky, kx), kx = kx, ky = ky, k2 = k2)
end
