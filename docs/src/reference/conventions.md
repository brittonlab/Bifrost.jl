# [Conventions](@id conventions)

The units, names, frames, and signs that Bifrost uses throughout.

## Units

Every quantity is in SI units, and every angle is in radians.

| Quantity | Unit |
| :--- | :--- |
| length, arc length, radius, diameter, wavelength | m |
| angle, phase, retardance | rad |
| twist rate, spin rate, birefringence | rad/m |
| temperature | K |
| tension | N |
| time, delay, frequency derivative of a Jones matrix | s |
| optical frequency, frequency offset, linewidth | Hz |
| angular frequency: an argument named `Ω` or `Ω_B`, and `RAMAN_PEAK_OMEGA` | rad/s |
| optical power | W |

Where a name could leave its unit in doubt, the name ends with the unit: `T_ref_K`,
`λ_m`, `core_diameter_m`, `linewidth_Hz`.

## Names of derivatives

The derivative of a quantity is named by the quantity followed by the variable of
differentiation. `J_dw` is the derivative of the Jones matrix `J` with respect to angular
frequency, and `n_phase_eff_dw` that of the effective index. Functions of the cross
section and the material also use `_dω` for angular frequency, as in `n_core_dω`, and
`_dV` for the normalized frequency.

## The lab and its ports

A [`PathModel`](@ref) starts at the origin of the lab, heading along ``+x``. That point is
the input port. A path that ends with [`labframe!`](@ref) arrives at the output port,
heading along ``+x`` again.

At both ports, the horizontal polarization, H, lies along ``+y``, and the vertical
polarization, V, lies along ``+z``. A Jones matrix in a [`PropagationSolution`](@ref) is
written in this basis: its columns belong to H and V at the input, and its rows to H and
V at the output.

## The transverse frame along the fiber

Between the ports, the two transverse axes are carried along the fiber without rotation
about its tangent. [`bishop_frame`](@ref) returns them at any arc length. At the input
port they are the lab's horizontal and vertical.

- The `axis_angle` of a bend, a helix, or a catenary is measured from these transverse
  axes only at the start of the path, where an `axis_angle` of 0 curves a bend or a helix
  toward the horizontal, and a catenary away from it. After a curve, `axis_angle` is
  measured in the frame in which that curve ends, and the curve has turned that frame by
  its own `axis_angle`. A bend with an `axis_angle` of 0 that follows another bend therefore
  continues it in the same plane.
- The `ellipticity_axis_angle` of a cross section is the angle of the major axis of the
  core, measured from the first transverse axis toward the second.

## Polarization

```@docs
Bifrost.PolarizationMath
```

## Signs of birefringence

```@docs
Bifrost.FiberPath
```
