# [Publications](@id publications)

Bifrost is described in three papers, listed here in the order of their work. For each
paper whose source is in Bifrost's repository, its pages give the abstract and the list
of its figures, each linked to the file that makes it and to the rendered figure notebook.

## The Python release

```@bibliography
Pages = []
Canonical = false

bibkey:banner2026a
```

The first paper introduced BIFROST, a Python package released at
[JQIamo/BIFROST](https://github.com/JQIamo/BIFROST). It computes the birefringence of
each segment of a fiber from physical parameters, in place of a birefringence chosen at
random: the glass composition, the bend radius, the tension, the twist rate, and the
temperature. From that birefringence it computes the polarization mode dispersion of the
fiber. Its fiber is a chain of segments whose birefringence axes are fixed, without a route
in space or a continuous spin. Bifrost, the Julia package these pages document, grew out
of this work.

## The Julia release

P. R. Banner, P. Shahi, and J. W. Britton, *Modeling polarization in spun, arbitrarily
routed optical fiber with Bifrost.jl*. In preparation for Physical Review Applied.

The second paper presents Bifrost as a Julia package, redesigned from the Python release.
A fiber follows a route in three dimensions, built from straight segments, bends,
helices, and catenaries. Spin enters as a continuous rotation of the birefringence axes of
the core. An adaptive integrator with error control computes the Jones matrix and its
derivative with respect to optical frequency, which gives the differential group delay.
Any input may be uncertain. The demonstrations reproduce closed-form results and published
measurements, among them the differential group delay of spun fiber and the geometric
phase of helically wound fiber.

- [The paper](@ref 2026_julia_release): its abstract and its figures.
- [The figure notebooks](@ref 2026_julia_release-notebooks), rendered by Pluto.

## Nonlinear scattering

P. Shahi, P. R. Banner, and J. W. Britton, *Modeling Raman and Brillouin scattering in
optical fibers with Bifrost.jl*. In preparation.

The third paper describes Bifrost's models of spontaneous and stimulated Raman and
Brillouin scattering, which the Julia release leaves to it. They are the module
[`Bifrost.Nonlinear`](@ref nonlinear), and the
[guide to nonlinear scattering](@ref how-to-compute-nonlinear-scattering) shows their use.

## The linking demo

*Linking a paper to the Bifrost manual* is not a paper: it is the worked example, in
Bifrost's repository, of how a paper's PDF links to this manual.

- [The demo](@ref demo), its abstract and its figure.
- [Its figure notebook](@ref demo-notebooks) and [the test it cites](@ref demo-tests).
