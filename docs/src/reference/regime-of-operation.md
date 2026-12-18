# [Regime of Operation](@id regime-of-operation)

The conditions under which Bifrost's model of a fiber holds, what the model includes and
leaves out, and which conditions Bifrost checks. Outside a condition that Bifrost checks,
a calculation stops with an error. Outside a condition that it does not check, a
calculation returns a number, and the number is not to be trusted.

## What is modeled

- A single-mode fiber with a step-index core, guiding its fundamental mode.
- Glasses: silica doped with germania, for a core or a cladding, and silica doped with
  fluorine, for a cladding. Pure silica is the germania-doped glass with a fraction of
  zero.
- The index of each glass against wavelength and temperature, and with it the chromatic
  dispersion of the guided mode.
- Birefringence from four mechanisms: bending; tension along a bent fiber; a core that is
  not circular, together with the thermal stress frozen in around such a core; and twist.
- Spin: the rotation of the core's axes along the fiber.
- Temperature, uniform or set segment by segment: its effect on the indices, on the
  thermal stress, and on the length of the fiber.
- The phase common to both polarizations, with the shifts that the stress frozen in at
  the draw, the bend stress, and the tension add to it.
- Raman and Brillouin gain, spontaneous noise, and thresholds. The
  [polarization-resolved scattering model](@ref polarized-scattering) gives the noise
  behind an analyzer and the small-signal gain of a seeded wave for an undepleted pump.

## What is not modeled

- Loss of any kind in the propagation of polarization: the Jones matrix is unitary. Loss
  from bending is not modeled either.
- Polarization-dependent loss.
- A cladding that is not circular, and a core that is not concentric with its cladding.
- Stress applied from outside across the fiber, such as a clamp or a pressing plate.
- Electric and magnetic fields.
- Kerr-induced polarization rotation and feedback of scattering on the pump polarization.
- Any index profile other than a step, and any dopant other than germania and fluorine.
- A second guided mode.
- The variation of the thermal expansion coefficients and of the photoelastic constants
  of the glasses with temperature. Both are held fixed.

## The conditions

| Condition | What sets it | Checked |
| :--- | :--- | :--- |
| Single mode: normalized frequency ``V < 2.405`` | Above this value the fiber [guides a second mode](@ref theory-materials-waveguide). | No. [`is_single_mode`](@ref) reports it. |
| Normalized frequency from 1.0 to 2.5 | The [eigenvalue of the guided mode](@ref theory-materials-waveguide) is solved over this range. | Only where the eigenvalue is used: the effective indices, the common phase `:phase`, and the birefringence of a core that is not circular. A circular core that is bent, twisted, or under tension returns a delay at any normalized frequency, with no error. |
| Weak guidance: the indices of the core and the cladding differ by much less than 1 | The [guided mode](@ref theory-materials-waveguide) and the [equation for the Jones matrix](@ref theory-propagation-equation) are found in this approximation. | No. |
| Core nearly circular: eccentricity squared much less than 1 | The [birefringence of the core's shape](@ref birefringence-ellipticity) is taken to first order in it. | No. An axis ratio below 1 is refused. |
| Bend radius much larger than the cladding radius | The [bend birefringence](@ref birefringence-bending) is taken to lowest order in their ratio. | A radius below 5 mm is refused, whatever the cladding radius. |
| Germania fraction from 0 to 0.05, molar | Bifrost's choice, not a published limit. Over it, the glass's properties mix linearly in molar fraction between silica and germania, as the [index model](@ref theory-materials-glass) describes. | Yes. |
| Fluorine fraction from 0 to 2% by weight, a molar fraction from 0 to 0.0601 | The range measured for the [index step](@ref theory-materials-glass) [bibkey:fleming1983a](@cite). | Yes. |
| Tension up to a stress of 0.69 GPa in the cladding, 8.468 N for a 125 µm cladding | The minimum proof stress of ITU-T G.652 fiber [bibkey:international2024a](@cite), which the sheet of [bibkey:corning2024a](@cite) also prints. | Yes, in a fiber. [`birefringence_tension_axial`](@ref Bifrost.FiberCS._birefringence_tension_axial), called on its own, does not check it. |
| Effective area of the mode: ``1.2 \le V \le 2.4`` | [`mode_area_eff`](@ref) takes the area from the Petermann form of the spot size [bibkey:hussey1985a](@cite). That form extends the Gaussian approximation of the mode, which is calibrated over this range [bibkey:marcuse1978a](@cite). Over this range, the area is within 5% of that of the exact mode. | A warning, and another above ``V = 2.405``. |

Temperature and wavelength are limited by the data behind each glass:

| Glass | Temperature | Wavelength | What sets it |
| :--- | :--- | :--- | :--- |
| Germania-doped silica | 200 K to 325 K | 1.3 µm to 1.7 µm | The index of germania [bibkey:fleming1984a](@cite) was measured near 24 °C, and its thermo-optic coefficient from 200 K to 300 K [bibkey:rego2024a](@cite). The range is an estimate. |
| Fluorine-doped silica | 293.15 K to 303.15 K | 0.4 µm to 1.6932 µm | The index was measured from 365 nm to 1693.2 nm near 25 °C [bibkey:fleming1983a](@cite). |
| Pure silica, as a material | 30 K to 325 K | 0.4 µm to 2.6 µm | The index was measured from 30 K to 310 K and from 0.4 µm to 2.6 µm [bibkey:leviton2006a](@cite). The range is an estimate. |

Both limits are checked wherever a calculation uses the glass. The one exception is the
differential group delay, `:dgd`, of a straight fiber with a circular core, no twist, and
no connector, `labframe!` included, which is zero at any wavelength or temperature,
without an error; its common phase, `:phase`, is checked. A fiber is limited by its most
restricted glass, so a fiber with a germania-doped core operates from 1.3 µm to 1.7 µm.
[`dispersion_parameter`](@ref) and [`cross_section_report`](@ref CrossSectionReport) take a
derivative by sampling the wavelength 0.1 nm to either side (the `dλ` keyword of
`dispersion_parameter`), so they
refuse the two ends of the window themselves. To read the limits of a glass, call
[`runtime_range`](@ref).

Nonlinear scattering has limits of its own. The pump wavelength lies within the range of
the core glass: a core of fluorine-doped silica has no nonlinear index, so every core that
can be used starts at 1.3 µm. For Raman scattering it also lies below 1.6 µm, the upper end
of the range over which the nonlinear index of silica is known
[bibkey:milam1998a](@cite). Where the loss of the fiber is taken from
[`smf28_attenuation`](@ref), the wavelength lies between 1.26 µm and 1.7 µm. Brillouin
scattering is modeled only in the backward direction and only for germania-doped silica,
from 200 K to 300 K. Each of these limits is checked. These inputs are not checked:

- the Raman fraction `fR`, which scales the gain in proportion beyond its range of 0 to 1;
- the attenuation `α`, where a negative value is read as zero;
- the length of the fiber, where a negative length gives a negative threshold; and
- the temperature of [`thermal_phonon_number`](@ref), where a negative temperature gives a
  negative occupation.

## Properties that fluorine-doped silica lacks

The thermal expansion coefficient and the photoelastic constants of fluorine-doped silica
are not modeled. A calculation that needs one of them stops with an
[`UnsupportedPropertyError`](@ref) whose message names the property, `cte` for the
thermal expansion coefficient. In consequence:

- a fluorine-doped core cannot be solved;
- a fiber with a fluorine-doped cladding and a circular core can be solved for `:J`,
  `:J_dw`, and `:dgd`, but not for its common phase, `:phase`, and not with a `:T_K`
  note on any segment;
- a fiber with a fluorine-doped cladding and a core that is not circular cannot be solved
  for any quantity;
- [`n_phase_total`](@ref), [`n_group_total`](@ref), [`dispersion_parameter`](@ref), and
  [`cross_section_report`](@ref CrossSectionReport) fail for a cross section with a
  fluorine-doped cladding;
- [`brillouin_freq_shift`](@ref) fails for it too, with an `ArgumentError`, since
  Brillouin scattering is modeled only for germania-doped silica; and
- [`normalized_frequency`](@ref), [`is_single_mode`](@ref), [`n_phase_eff`](@ref),
  [`n_group_eff`](@ref), and [`mode_area_eff`](@ref) hold for such a cross section.

The density, the elastic moduli, and the acoustic velocity of fluorine-doped silica rest
on measurements [bibkey:wei2003a](@cite) over a narrower range than its index: from
293.15 K to 299.15 K, and a fluorine molar fraction up to 0.0476. Outside it they stop
with an `ArgumentError`. A `:tension` note on a fiber with such a cladding uses them, so
its reference temperature must lie in that range.

## What the errors look like

```@setup regime
using Bifrost
```

A wavelength outside the range of a glass:

```@repl regime
path = PathModel();
bend!(path; radius = 0.03, angle = 2π);
fiber = solve(FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15));
solve(PropagationProblem(fiber, 1.75e-6; quantities = (:dgd,)))
```

A segment whose temperature leaves the range:

```@repl regime
path = PathModel();
bend!(path; radius = 0.03, angle = 2π, meta = [MetaAdd(:T_K, 40.0)]);
fiber = solve(FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15));
solve(PropagationProblem(fiber, 1550e-9; quantities = (:dgd,)))
```

A bend sharper than 5 mm:

```@repl regime
path = PathModel();
bend!(path; radius = 0.004, angle = 2π);
solve(FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15))
```

A tension above the proof stress:

```@repl regime
path = PathModel();
bend!(path; radius = 0.03, angle = 2π, meta = [MetaAdd(:tension, 9.0)]);
solve(FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15))
```

A core glass without photoelastic constants:

```@repl regime
core = SilicaFluorinatedGlass(0.0);
cladding = SilicaFluorinatedGlass(0.01);
cross_section = StepIndexCrossSection(core, cladding, 8.2e-6, 125e-6);
path = PathModel();
bend!(path; radius = 0.03, angle = 2π);
fiber = solve(FiberModel(path; cross_section = cross_section, T_ref_K = 297.15));
solve(PropagationProblem(fiber, 1550e-9; quantities = (:dgd,)))
```

A fiber that guides a second mode raises no error. The nominal core of `SMF28()` puts its
cutoff wavelength, from [`cutoff_wavelength`](@ref), at 1306 nm, inside the window of its
germania-doped core. At 1300 nm it guides a second mode, and the solve returns a delay all
the same:

```@repl regime
cutoff_wavelength(SMF28(), 297.15)
is_single_mode(SMF28(), 1300e-9, 297.15)
path = PathModel();
bend!(path; radius = 0.03, angle = 2π);
fiber = solve(FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15));
solve(PropagationProblem(fiber, 1300e-9; quantities = (:dgd,))).dgd
```

## [Connectors that cannot be placed](@id regime-connector-errors)

A [`jumpto!`](@ref) or [`labframe!`](@ref) connector is an arc, a straight, and a second
arc, each arc of radius `min_bend_radius`. [Connectors](@ref theory-connectors) explains
its geometry. A connector that does not exist stops [`solve`](@ref solve(::FiberModel))
with a [`BuildSiteError`](@ref) whose `cause` is a [`ConnectorInfeasibleError`](@ref). The
error carries these fields, in meters:

- `radius_m`, the requested bend radius;
- `chord_m`, the distance from the start to the target;
- `radius_max_m`, the largest radius at which a connector exists, zero where none does;
  and
- `chord_min_m`, the shortest distance from the start, along the same line, at which the
  target admits the requested radius, `Inf` where no distance does.

Each of its six kinds has a subsection. All use the same helper, which authors a path that
holds only the connector:

```@setup connector_errors
using Bifrost
```

```@example connector_errors
function connector_model(point, incoming_tangent; min_bend_radius = 0.25)
    path = PathModel()
    jumpto!(path; point, incoming_tangent, min_bend_radius)
    return FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15)
end
nothing # hide
```

### [Target coincides with the start](@id connector-target-coincides-with-start)

The kind is `:target_coincides_with_start`: the target lies within 1e-12 m of the start,
so there is no direction to leave in.

```@repl connector_errors
solve(connector_model((0.0, 0.0, 0.0), (1.0, 0.0, 0.0)))
```

The fix is to move the target.

### [Target behind the start](@id connector-target-behind-start)

The kind is `:target_behind_start`: the target lies directly behind the start tangent.
No radius and no distance along that line works.

```@repl connector_errors
solve(connector_model((-1.0, 0.0, 0.0), (1.0, 0.0, 0.0)))
```

The fix is to move the target sideways. [Choose a target the connector can
reach](@ref connector-reachable-targets) gives the offset needed.

### [Arrival faces the start](@id connector-arrival-faces-start)

The kind is `:arrival_faces_start`: the arrival tangent points straight back at the start,
and no radius works.

```@repl connector_errors
solve(connector_model((1.0, 0.0, 0.0), (-1.0, 0.0, 0.0)))
```

The fix is to change the arrival tangent, or to move the target sideways.

### [No room to turn](@id connector-no-room-to-turn)

The kind is `:no_room_to_turn`: at the largest workable radius an arc would have to turn
half a turn. Here the fiber must reverse, and a reversal needs a sideways offset of at
least twice the bend radius, 0.5 m here, and the target is offset by 0.3 m:

```@repl connector_errors
solve(connector_model((1.0, 0.3, 0.0), (-1.0, 0.0, 0.0)))
```

The fix is a smaller radius, a farther target, or a target moved sideways. The error gives
the first two as numbers: a radius of at most 0.1499 m, or a distance of at least 1.741 m
along the same line.

### [Target too close](@id connector-target-too-close)

The kind is `:target_too_close`: at the largest workable radius the two arcs meet and the
straight between them shrinks to nothing. Here the target is straight ahead, and the
fiber must arrive heading along ``+y``:

```@repl connector_errors
solve(connector_model((0.3, 0.0, 0.0), (0.0, 1.0, 0.0)))
```

The fix is a smaller radius, or a farther target.

### [No solution](@id connector-no-solution)

The kind is `:no_solution`: the connector ends at the largest workable radius, and Bifrost
could establish neither of the two reasons above. A target beside the start, with the
fiber to arrive heading the way it left, is the borderline case between them. The target
lies at a right angle to the start tangent, and each arc must turn half a turn:

```@repl connector_errors
solve(connector_model((0.0, 0.3, 0.0), (1.0, 0.0, 0.0)))
```

The fix is as for `:no_room_to_turn`. The radius and the distance in the error are still
right: the largest workable radius is 0.075 m, and the shortest distance is 1.0 m, which
is four times the requested radius ``R`` of 0.25 m. This target
is the borderline between the two kinds above, and Bifrost does not always tell which
applies. At the default radius, targets beside the start at distances from 0.05 m to
0.25 m, and at 0.5 m, are named `:target_too_close`, and those at 0.26 m and 0.3 m are
named `:no_solution`. A target a little short of the right angle is named
`:target_too_close`, and one a little beyond it `:no_room_to_turn`.

## [Expansion joint errors](@id regime-connector-joint-errors)

In a fiber where any segment carries `:T_K` or `:tension` meta, every connector has an
expansion joint, which [Keep a connector's length under strain](@ref connector-strain)
describes. When the joint cannot give a connector the length that it must have, the
`BuildSiteError` has a [`ConnectorJointError`](@ref) as its `cause`. It carries the length
required, `length_m`, the shortest and the longest length that the joint allows,
`length_min_m` and `length_max_m`, and the bend radius, `radius_m`, all in meters.

### [Joint out of travel](@id connector-joint-out-of-travel)

The kind is `:joint_out_of_travel`: the joint angle would leave the range from 0 to 90°.
A fiber of 1000 m, cooled by 60 K, shortens by more than the joint at 30° can take up:

```@example connector_errors
function cooled_lane_change(; joint_angle = π / 6)
    path = PathModel()
    straight!(path; length = 1000.0, meta = [MetaAdd(:T_K, -60.0)])
    jumpto!(path; point = (1001.5, 0.5, 0.0), incoming_tangent = (1.0, 0.0, 0.0),
            joint_angle)
    return FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15)
end
nothing # hide
```

```@repl connector_errors
solve(cooled_lane_change())
```

The stage of the `BuildSiteError` is `:placement`: the connector was resolving where the
fiber as authored places it. The fix is a different `joint_angle`, or a geometry with more
slack. [Size the joint](@ref connector-size-the-joint) shows how to choose the angle; here a
`joint_angle` of 35° suffices:

```@example connector_errors
fiber = solve(cooled_lane_change(; joint_angle = deg2rad(35)))
path_length(fiber.path)
```

### [Joint does not fit](@id connector-joint-does-not-fit)

The kind is `:joint_does_not_fit`: the joint would be wider than the straight of the
connector. A joint of 30° needs 0.5 m of straight, and the connector here has 0.3 m:

```@example connector_errors
function short_straight(; joint_angle = π / 6)
    path = PathModel()
    straight!(path; length = 1.0, meta = [MetaAdd(:T_K, 10.0)])
    jumpto!(path; point = (1.3, 0.0, 0.0), incoming_tangent = (1.0, 0.0, 0.0),
            joint_angle)
    return FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15)
end
nothing # hide
```

```@repl connector_errors
solve(short_straight())
```

The stage is `:placement_unstrained`, and the message says "resolving its placement in the
unstrained fiber". The connector's unstrained length is read from the unstrained fiber, so
the fiber must build there too, with the joint at its nominal angle. The length in the
error, 0.3236 m, is that of the unstrained connector: its straight of 0.3 m and the
0.0236 m of the joint. The fix is a smaller radius, a smaller `joint_angle`, or a longer
straight:

```@example connector_errors
fiber = solve(short_straight(; joint_angle = deg2rad(10)))
path_length(fiber.path)
```

### A connector with no solution in the unstrained fiber

A connector that has no solution in the unstrained fiber fails there, with the geometry of
the unstrained fiber in its error. The stage is again `:placement_unstrained`:

```@repl connector_errors
path = PathModel();
straight!(path; length = 1.0, meta = [MetaAdd(:T_K, 10.0)]);
jumpto!(path; point = (1.0, 0.3, 0.0), incoming_tangent = (-1.0, 0.0, 0.0));
solve(FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15))
```

### A lab connector of zero length

A [`labframe!`](@ref) connector that already lies at the lab point has zero length and no
joint, so strain that moves the end of the fiber off the lab point is an error. Here the
heated straight ends beyond the lab point, which then lies behind it, and the error is an
infeasible connector. Cooling the straight instead leaves a gap that the connector would
have to fill, and the error is a joint error that asks for a length of 0 m.

```@repl connector_errors
path = PathModel();
straight!(path; length = 1.0, meta = [MetaAdd(:T_K, 50.0)]);
labframe!(path; point = (1.0, 0.0, 0.0));
solve(FiberModel(path; cross_section = SMF28(), T_ref_K = 297.15))
```
