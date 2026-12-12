"""
path-geometry-perturb.jl

Domain-agnostic perturbation mechanism for the geometry layer.

`build(pb)` applies the meta the geometry layer can interpret on its own —
`MetaAdd`/`MetaMul` whose symbol names one of a segment's *own* struct fields
(`:length`, `:radius`, …) — via `_apply_field_meta`, always and
unconditionally. Any meta this layer does not recognize (e.g. a foreign
annotation) is carried through untouched; interpretation of foreign meta is the
consuming layer's job.

The companion transform [`_scale_length_fields`](@ref) multiplies a segment's
length-dimensioned fields by a scalar factor. It is the reusable mechanism that a
consuming layer uses to apply isotropic expansion, supplying both the factor and
the replacement meta. Nothing here references external domain properties.

Which fields are length-dimensioned is declared per segment type by
[`_length_fields`](@ref); a new `AbstractPathSegment` that omits it errors loudly
when perturbed, so the extension point is self-documenting.
"""

# Segment types (StraightSegment, …, JumpTo), the meta vocabulary
# (meta_combine, segment_meta), and AbstractPathSegment are all defined in
# path-geometry.jl / path-geometry-meta.jl, which are in scope when this file is
# included.

"""
    _length_fields(seg) -> Tuple{Vararg{Symbol}}

The length-dimensioned fields of `seg` that scale with an isotropic factor `τ`.
Dimensionless fields (angles, turns) are omitted. The inverse-length `twist`
rate is handled separately by [`_scale_length_fields`](@ref) (divided, not
multiplied). Each concrete `AbstractPathSegment` must declare this; the fallback
errors so a newly added segment type cannot be silently mis-scaled.
"""
_length_fields(::StraightSegment) = (:length,)
_length_fields(::BendSegment)     = (:radius,)
_length_fields(::CatenarySegment) = (:a, :length)
_length_fields(::HelixSegment)    = (:radius, :pitch)

"""
    _length_fields(::JumpTo) -> ()

Declared empty: a connector's arc length is an output of the connector solve, not an
authored field, so there is nothing for an isotropic factor to multiply. The fiber layer
sets the length of every connector in a strained fiber through `build`'s
`connector_lengths` instead (see [`_scale_length_fields`](@ref)).
"""
_length_fields(::JumpTo) = ()
_length_fields(::_LabFrameConnectorSpec) = ()

# A rotator is a point: it has no length to scale.
_length_fields(::RotatorSegment) = ()
_length_fields(seg::AbstractPathSegment) = error(
    "perturb: $(typeof(seg)) does not declare _length_fields; add a method listing " *
    "its length-dimensioned fields so isotropic scaling is well-defined.")

# Reconstruct a segment of the same type from its non-`meta` field values (in
# declaration order) plus a meta vector, using the *outer* (UnionAll) constructor
# so the element type re-promotes from the new field values.
_reconstruct_segment(seg::AbstractPathSegment, vals, new_meta) =
    (Base.typename(typeof(seg)).wrapper)(vals...; meta = new_meta)

function _reconstruct_segment(seg::_LabFrameConnectorSpec, vals, new_meta)
    f = NamedTuple{filter(!=(:meta), fieldnames(typeof(seg)))}(Tuple(vals))
    return _LabFrameConnectorSpec(f.min_bend_radius, f.twist; point = f.point,
                                  joint_angle = f.joint_angle, meta = new_meta)
end

# Scale a `TwistRate` (rad/m) inversely by `factor`. Mechanical twist is an
# inverse-length rate: under an isotropic length scaling by `factor`, the total
# turns `∫τ_m ds` are conserved, so the rate divides by `factor`.
_scale_inverse_twist_rate(::Nothing, _factor) = nothing
_scale_inverse_twist_rate(rate::Real, factor) = rate / factor

"""
    _scale_length_fields(seg, factor, new_meta) -> AbstractPathSegment

Return a copy of `seg` with every length-dimensioned field (see
`_length_fields`) multiplied by `factor`, the inverse-length `twist` rate
divided by `factor` (conserving total turns; see `_scale_inverse_twist_rate`),
all other fields preserved, and `meta` replaced by `new_meta`. Broadcasting
(`.* factor`) covers both scalar and tuple-valued length fields. Domain-agnostic:
the caller chooses `factor`.
"""
function _scale_length_fields(seg::AbstractPathSegment, factor, new_meta)
    lf   = _length_fields(seg)
    keep = filter(!=(:meta), fieldnames(typeof(seg)))
    vals = map(keep) do f
        if f === :twist
            # inverse-length rate: divide so total turns are conserved
            _scale_inverse_twist_rate(getfield(seg, f), factor)
        elseif f in lf
            # length-dimensioned field: multiply
            getfield(seg, f) .* factor
        else
            getfield(seg, f)
        end
    end
    return _reconstruct_segment(seg, vals, new_meta)
end

# A JumpTo has no length field to scale (see `_length_fields(::JumpTo)`): its endpoint is
# fixed, so its length is held by its expansion joint. Scaling one field-wise is an error
# rather than a silent no-op.
_scale_length_fields(::JumpTo, _factor, _new_meta) = error(
    "perturb: a JumpTo connector is not scaled field by field; the fiber layer strains " *
    "it by passing the length τ·L0 to build through connector_lengths, which its " *
    "expansion joint realizes at the fixed target (see _resolve_thermal_and_tension).")

"""
    _apply_field_meta(seg) -> AbstractPathSegment

Apply every `MetaAdd`/`MetaMul` whose symbol names one of `seg`'s own fields to
that field via [`meta_combine`](@ref), returning a reconstructed segment. Meta
whose symbol is not a field of `seg` is ignored (carried through unchanged), so
foreign annotations are inert here. Segments without meta are returned
unchanged.
"""
function _apply_field_meta(seg::AbstractPathSegment)
    isempty(segment_meta(seg)) && return seg
    keep = filter(!=(:meta), fieldnames(typeof(seg)))
    vals = map(f -> meta_combine(getfield(seg, f), seg, f), keep)
    return _reconstruct_segment(seg, vals, seg.meta)
end

# A JumpTo is resolved at placement and carries no field-level meta; pass through.
_apply_field_meta(seg::JumpTo) = seg
