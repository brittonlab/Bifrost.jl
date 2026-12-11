# Bifrost

Bifrost computes how a single-mode optical fiber changes the polarization of the light
that travels through it. A fiber is described by the path it follows in space, by the
glasses of its core and its cladding, by its temperature, by the twist and the tension
applied to it, and by the spin that was frozen into its glass when it was drawn. From that
description, Bifrost returns the fiber's Jones matrix from input to output, the derivative
of that matrix with respect to optical frequency, the differential group delay, and the
phase that both polarizations share.

The model is continuous along the fiber. At every point, the bend of the path, the twist
and the tension, and the shape of the core make the two polarizations travel at slightly
different speeds; that is, they make the fiber birefringent. Bifrost collects these local
contributions into a matrix ``K(s)`` and integrates the propagation equation

```math
\frac{dJ}{ds} = K(s)\,J(s), \qquad J(0) = I,
```

along the arc length ``s`` of the fiber, where ``J(s)`` is the Jones matrix of the fiber
from its input up to ``s``. Four mechanisms contribute to ``K``: bending, tension along a
bent fiber, a core that is not circular together with the thermal stress frozen in around
such a core, and twist. The spin of a fiber adds no birefringence; rather, it turns the
axes of the core along the fiber, and Bifrost follows that turning.

Two questions accompany every such calculation, and Bifrost makes both part of the
calculation. The first is how well the inputs are known. A length, a bend radius, a
temperature, a twist rate, or a dimension of the core may be given as a probability
distribution in place of a number. Bifrost draws samples of the uncertain inputs, computes
the fiber for every sample, and returns each result with all of its sampled values, so
that the spread of an output can be read directly. The second question is how accurate the
integration is. The accuracy is requested in the units of the output, as an angle on the
Poincaré sphere for the Jones matrix and as a time for the delay, and Bifrost refines the
integration until successive results agree to within the request.

Bifrost also computes the Raman and Brillouin scattering of a fiber: the gain, the noise
that the scattering adds to a signal, and the power at which the scattering becomes
stimulated.

## How the components combine

Bifrost consists of components that can each be used alone and that combine in one order.

- **[Materials](@ref material-properties)** stand alone. A glass gives its refractive
  index against wavelength and temperature, together with its elastic and photoelastic
  constants.
- **[Path geometry](@ref path-geometry-api)** stands alone, and contains no optics except
  [`rotator!`](@ref), which adds a rotation of the polarization at a point on the path. A
  path is a curve in three dimensions, assembled from straight segments, bends, helices,
  and catenaries, with connectors that route it to a chosen point.
- **A [cross section](@ref fiber-cross-section)** depends only on materials. It joins a
  core glass and a cladding glass with their diameters, and gives the properties of the
  guided mode and the birefringence that each mechanism produces.
- **A [fiber](@ref fiber-path)** depends on a cross section and a path. It binds the two
  at a reference temperature, with the fiber's spin.
- **[Propagation](@ref path-integral)** depends on all of these. It integrates the
  propagation equation along a fiber. Its results are read by
  [functions for polarization states and observables](@ref polarization-math) and by
  [plots](@ref plots).

The [Developers](@ref "Extending Bifrost") section describes this layering and how to add
to each component.

## Where the model holds

Bifrost models single-mode, step-index fibers of doped silica, within stated limits of
wavelength, temperature, and bend radius. A fiber with a germania-doped core, which every
preset has, is modeled from 1.3 µm to 1.7 µm and from 200 K to 325 K.
[Regime of Operation](@ref regime-of-operation) states those limits and lists what the
model leaves out.

## Where to go next

- **To learn Bifrost**, work through [Basic Usage](@ref basic-usage). It is written for a
  reader who knows optical fiber and has not used Bifrost, and it takes one fiber from its
  geometry to its differential group delay.
- **To get a task done**, go to the how-to guide for it:
  [build a path](@ref how-to-build-a-path),
  [make inputs uncertain](@ref how-to-make-inputs-uncertain),
  [solve to a stated accuracy](@ref how-to-solve-to-a-stated-accuracy),
  [run on many threads](@ref how-to-run-on-many-threads),
  [compute polarization observables](@ref how-to-compute-polarization-observables),
  [choose materials and a cross section](@ref how-to-choose-materials-and-a-cross-section),
  [plot a fiber and a result](@ref how-to-plot-a-fiber-and-a-result), or
  [compute nonlinear scattering](@ref how-to-compute-nonlinear-scattering).
- **To see Bifrost applied to a physics problem**, read a worked example:
  [steering polarization with fiber paddles](@ref worked-paddles),
  [reading a fiber's doping from its specification sheet](@ref worked-doping),
  [the drift of phase and polarization with temperature](@ref worked-drift),
  [calibrating the rotation from a twist](@ref worked-twist),
  [how tightly a fiber can be coiled](@ref worked-macrobend),
  [why fiber is spun](@ref worked-spun),
  [Raman noise between a classical and a quantum channel](@ref worked-raman), and
  [Raman gain for parallel and perpendicular light](@ref worked-polarized-raman).
- **To understand the physics and the numerical method**, read the Theory pages:
  [the transverse frame](@ref "The transverse frame and the birefringence gauge"),
  [the derivation of the propagation equation](@ref theory-propagation-equation), and
  [the geometry of a path](@ref theory-path-geometry).
- **To look something up**, use the Reference: the [conventions](@ref conventions) for
  units, signs, and frames, the [glossary](@ref glossary), the API pages, and the
  [bibliography](@ref bibliography).
- **To extend Bifrost**, read the [Developers](@ref "Developing") section.
