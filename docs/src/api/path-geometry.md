# [Paths](@id path-geometry-api)

The module `Bifrost.PathGeometry`: the authoring of a path, its segments and connectors,
the notes attached to segments, and the geometry of a built path. A built path is the
`path` of a solved [`Fiber`](@ref).

## Authoring

| Call | Appends |
| :--- | :--- |
| [`straight!`](@ref) | a straight segment |
| [`bend!`](@ref) | a circular arc |
| [`helix!`](@ref) | a helix |
| [`catenary!`](@ref) | a catenary |
| [`jumpto!`](@ref) | a connector to a point in the lab |
| [`labframe!`](@ref) | a connector to the lab's output port |
| [`rotator!`](@ref) | a rotation of the polarization, with no length |

## Meta

A segment takes notes in its `meta` option, as a list.

| Meta | Meaning |
| :--- | :--- |
| `Nickname(label)` | A name for the segment. |
| `MetaAdd(:name, value)` | Adds `value` to the property `name` of the segment. |
| `MetaMul(:name, factor)` | Multiplies the property `name` of the segment by `factor`. |
| `MetaAdd(:T_K, shift)` | Shifts the temperature of the segment by `shift`, in kelvin, from the fiber's `T_ref_K`. |
| `MetaAdd(:tension, force)` | Puts the segment under an axial tension of `force`, in newtons. |

`:T_K` and `:tension` take `MetaAdd` only; a `MetaMul` of either stops
[`solve`](@ref solve(::FiberModel)) with an error.

Where several notes name one property, the property becomes its value times every factor,
plus every added value. The properties of each segment are:

| Segment | Properties |
| :--- | :--- |
| straight | `:length`, `:twist` |
| bend | `:radius`, `:angle`, `:axis_angle`, `:twist` |
| helix | `:radius`, `:pitch`, `:turns`, `:axis_angle`, `:twist` |
| catenary | `:a`, `:length`, `:axis_angle`, `:twist` |

A note on `:twist` needs a segment given a `twist`, if only `twist = 0.0`; on a segment
without one it stops `solve` with a `BuildSiteError`. A note that names a property the
segment does not have is carried and has no effect. A connector made with `jumpto!` takes a
`Nickname`, a temperature shift, and a tension, and
no other note. `labframe!` takes no `meta`.

## Names

```@autodocs
Modules = [Bifrost.PathGeometry]
Order = [:type, :function, :constant]
Filter = api_entry
```
