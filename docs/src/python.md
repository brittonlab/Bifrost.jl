# [Python](@id python)

Bifrost is written in Julia, and the Python package `bifrost_py` lets a Python program
use it without writing Julia. Every function and type Bifrost exports is reachable from
Python under a Python spelling of its name, with the same arguments, defaults, and
checks as in Julia. The calculation runs in Julia; `bifrost_py` converts the values that
cross between the two languages, by their type, so that inputs written in Python reach
Bifrost as Julia values and results come back as Python values where Python has a
natural form for them.

This page says how to install and start `bifrost_py`, how Bifrost's names are spelled
in Python, which values become Python values and which stay Julia objects, and how to
plot Bifrost's results with matplotlib. One worked example shows the whole calculation.

## Installing

`bifrost_py` runs from a copy of the Bifrost repository, because it finds Bifrost's Julia
code by its own location there. Install it in editable mode, which leaves its files in
the repository instead of copying them into the Python environment; both routes below do
so.

First (1) install Julia 1.12 or later, for example with juliaup, so that `julia` is on
`PATH`, or name the executable in the environment variable `PYTHON_JULIAPKG_EXE`; then
(2) clone the repository and enter it:

```bash
git clone https://github.com/brittonlab/Bifrost.jl.git
cd Bifrost.jl
```

### With uv

uv keeps the Python environment in the repository, in `.venv`, pinned to the versions in
`uv.lock`. From the repository root:

```bash
uv sync
uv run python docs/python/bend_fiber.py
```

`uv run` runs a command in that environment; alternatively, activate it with
`source .venv/bin/activate`.

### With conda

Create an environment with Python 3.10 or later, then install `bifrost_py` into it with
pip, which reads the dependencies from `pyproject.toml`:

```bash
conda create -n bifrost python=3.12
conda activate bifrost
pip install -e .
python docs/python/bend_fiber.py
```

The `-e` makes the installation editable. These dependencies come from PyPI rather than
from conda's channels.

### The first start

The first time Bifrost starts in a new Python environment, juliacall, the package
through which Python runs Julia, makes a small Julia environment of its own inside the
Python environment, and Bifrost installs its Julia dependencies. This takes several
minutes, once.

## Starting Bifrost from Python

```python
import bifrost_py as bf
```

Importing the package does not start Julia. Julia starts at the first use of a Bifrost
name, which takes on the order of a minute the first time, while Julia compiles
Bifrost. To choose the number of Julia threads, start Julia explicitly before any other
use, with `bf.start(threads=4)`. [How to run on many threads](@ref
how-to-run-on-many-threads) puts the threads to work.

Starting Bifrost also writes editor stubs, `src/bifrost_py/__init__.pyi`, so that an
editor shows each Bifrost name with its Julia docstring. A later start rewrites them
when Bifrost's Julia sources have changed.

## Names in Python

Python spells Bifrost's names in ASCII:

| Julia | Python | Rule |
| :--- | :--- | :--- |
| `straight!` | `straight_b` | a trailing `!` becomes `_b` |
| `λ_m` | `lambda_m` | a Greek letter is spelled out |
| `generator_Kω` | `generator_Kw` | `ω` is spelled `w`, as in `J_dw` |
| `:J` | `"J"` | a Julia `Symbol` argument is a string |

The names are those Bifrost exports. The developer diagnostics of `Bifrost.Plots` join
them after `bf.load_plots()`. The distributions a [`ParticleGroup`](@ref) draws from
come from Julia's Distributions and TruncatedDistributions packages, whose names are
reachable as `bf.dist`, for example `bf.dist.Normal(0.0, 1.0)` or
`bf.dist.BasicBoxTruncatedMvNormal`. No other Julia names are reachable.

`help(bf.solve)` shows a function's Julia docstring. `bf.doc` prints the docstring of
anything reached through `bf`, a type included, as in `bf.doc(bf.PathModel)`.

## A worked example

The example draws a bend radius from a distribution, propagates every sample of the
fiber, and reads the spread of the differential group delay (DGD). Its steps are those
of the Julia examples in [How to make inputs uncertain](@ref how-to-make-inputs-uncertain).

```python
import math
import bifrost_py as bf

group = bf.ParticleGroup()
bf.newparticle_b(group, "radius_m", bf.dist.Uniform(0.01, 0.02))
draw, radius_m = bf.solve(group, nsamples=100)

path = bf.PathModel()
bf.straight_b(path, length=0.1, meta=[bf.Nickname("lead-in")])
bf.bend_b(path, radius=radius_m, angle=math.pi / 2)
bf.straight_b(path, length=0.1)
bf.labframe_b(path)

model = bf.FiberModel(path, cross_section=bf.SMF28(), T_ref_K=297.15)
fiber = bf.solve(model, uncertainty=draw)
problem = bf.PropagationProblem(fiber, 1550e-9, quantities=("J", "J_dw"))
solution = bf.solve(problem)

solution.J.shape            # (2, 2, 100)
dgd = bf.solve(bf.PropagationProblem(fiber, 1550e-9, quantities=("dgd",))).dgd
dgd.mean, dgd.std           # seconds
```

The example (1) registers the uncertain radius with a [`ParticleGroup`](@ref) and draws
100 samples of it; (2) authors a [`PathModel`](@ref) with that radius, a `Nickname` on
the lead-in, and the connector to the lab frame; (3) binds the path to a cross section
in a [`FiberModel`](@ref) and realizes it for the draw; and (4) solves two
[`PropagationProblem`](@ref)s, one for the Jones matrix and its frequency derivative and
one for the DGD. The repository's `docs/python` directory holds this example and others
as Python files to run.

## Where values live

A value crossing from Julia to Python becomes a Python value when Python has a natural
form for it; otherwise it stays a Julia object, which Python holds and passes back to
Bifrost unchanged.

| Julia value | In Python |
| :--- | :--- |
| a number, a string, `nothing`, a tuple | a number, a string, `None`, a tuple |
| an array of numbers, such as the arc lengths `bf.fiber_breakpoints` returns | a numpy array, copied |
| an array of uncertain values, such as `J` of an uncertain fiber | a numpy array with the sample axis last, `(2, 2, N)` |
| one uncertain value, such as a drawn input or the DGD of an uncertain fiber | `bf.mcm.Particles`, its samples in `.particles` |
| a result: a propagation solution and its run statistics, a sampled path, a cross-section report, a nonlinear spectrum | an object whose fields are attributes |
| a polarization state or operator, such as a `StokesVector`, or `J` of a fiber without uncertainty | a Julia object, indexed from 0 like a numpy array; `np.asarray` copies its entries |
| a model, a fiber, a path, a draw, a cross section | a Julia object |

A field of a solution that was not requested, such as `solution.dgd` above, raises
`AttributeError` with a message naming the quantities that were computed. The fields of
a Julia object, such as `fiber.path`, are read as attributes and stay Julia objects.

In the other direction, a Python value becomes the Julia value Bifrost expects: a list
becomes a Julia vector, a `bf.mcm.Particles` becomes an uncertain value with the same
samples in the same order, a `types.SimpleNamespace` becomes a Julia named tuple with
the same fields in the same order, and a Python function becomes a Julia function. The
sinusoidal spin of a [`FiberModel`](@ref), for example, is given as a `SimpleNamespace`,
as the next section shows.

An uncertain input goes back to Bifrost as the `bf.mcm.Particles` that the draw returned,
so that its samples stay matched to the draw. Arithmetic on a `bf.mcm.Particles` acts
sample by sample, with a number or with another `bf.mcm.Particles` of the same draw, and
its result goes back in the same way, as in `length=2 * length_m` for an uncertain
`length_m`. Two `bf.mcm.Particles` of different sizes raise a `ValueError`; two of the same
size from different draws combine without an error, and pair unrelated samples. A numpy
array of samples is an ordinary array to Bifrost, not an uncertain value, and combined
with a `bf.mcm.Particles` it raises a `TypeError`. The draws use Julia's default
random-number generator, which Python cannot seed, so two runs draw different samples.

## Spinning the fiber

A fiber drawn while it rotates has its core's axes turning along its length, so the
birefringence of an elliptical core largely averages out. The spin is given to the
[`FiberModel`](@ref) as its rate in radians per meter: a constant, or the sinusoid
``\text{offset} + \text{amplitude} \cdot \sin(\text{wavenumber} \cdot s + \text{phase})``,
written as a `SimpleNamespace` whose fields are in that order: the offset and the
amplitude in radians per meter, the wavenumber in radians per meter of unstrained length
`s`, and
the phase in radians. Any of the four numbers may be uncertain.

```python
from types import SimpleNamespace

spun_path = bf.PathModel()
bf.straight_b(spun_path, length=0.5)
bf.bend_b(spun_path, radius=0.03, angle=math.pi / 2)
bf.straight_b(spun_path, length=0.5)
elliptical = bf.SMF28(ellipticity_axis_ratio=1.02)

constant_model = bf.FiberModel(spun_path, cross_section=elliptical, T_ref_K=297.15,
                               spin=20.0)

sinusoid = SimpleNamespace(offset=0.0, amplitude=30.0, wavenumber=2 * math.pi / 0.1,
                           phase=0.0)
sinusoid_model = bf.FiberModel(spun_path, cross_section=elliptical, T_ref_K=297.15,
                               spin=sinusoid)

spin_group = bf.ParticleGroup()
bf.newparticle_b(spin_group, "amplitude", bf.dist.Normal(30.0, 3.0))
spin_draw, amplitude = bf.solve(spin_group, nsamples=50)
uncertain_sinusoid = SimpleNamespace(offset=0.0, amplitude=amplitude,
                                     wavenumber=2 * math.pi / 0.1, phase=0.0)
uncertain_model = bf.FiberModel(spun_path, cross_section=elliptical, T_ref_K=297.15,
                                spin=uncertain_sinusoid)

for model, draw in [(constant_model, None), (sinusoid_model, None),
                    (uncertain_model, spin_draw)]:
    fiber = bf.solve(model, uncertainty=draw)
    problem = bf.PropagationProblem(fiber, 1550e-9, quantities=("dgd",))
    print(bf.solve(problem).dgd)
```

Without spin, this fiber's DGD is 5.3 fs; a constant spin of 20 rad/m brings it to
0.51 fs, and the sinusoid to 4.2 fs, with a spread of about 0.2 fs from the uncertain
amplitude; the spread changes a little from one draw to the next.

## Plotting with matplotlib

Bifrost's plotting functions in Julia are recipes for Julia's Plots package, and Plots is
not reachable from Python. Python plots Bifrost's numbers instead: Bifrost's functions
return them, and matplotlib draws them.

### A first plot: the centerline

The plot wanted most often is the fiber's centerline. `bf.sample_path` samples it along
the whole length, placing samples by the angle through which the fiber bends, twists, and
spins, or by its share of the length where that gives more, with a few on every segment;
each sample
holds its position. Stacking the positions gives one row per sample:

```python
import matplotlib.pyplot as plt
import numpy as np

bend_path = bf.PathModel()
bf.straight_b(bend_path, length=1.0)
bf.bend_b(bend_path, radius=0.5, angle=math.pi / 2)
bf.straight_b(bend_path, length=1.0)
bend_model = bf.FiberModel(bend_path, cross_section=bf.SMF28(), T_ref_K=297.15)
bend_fiber = bf.solve(bend_model)

centerline = bf.sample_path(bend_fiber.path, 0.0, bf.s_end(bend_fiber.path), fidelity=3.0)
xyz = np.array([sample.position for sample in centerline.samples])

ax = plt.figure().add_subplot(projection="3d")
ax.plot(xyz[:, 0], xyz[:, 1], xyz[:, 2])
ax.set_aspect("equal")
ax.set_xlabel("x (m)")
ax.set_ylabel("y (m)")
ax.set_zlabel("z (m)")
plt.show()
```

`fidelity` scales the number of samples. Equal scales on the three axes show the shape
as it is; without them, matplotlib stretches each axis to fit its data, and a flat
path's coordinate that is zero up to rounding is drawn as if it varied.

### What else can be plotted

The functions below return the numbers behind other plots.

| To plot | Call | Returns |
| :--- | :--- | :--- |
| the fiber's frame along its length | `bf.sample(fiber.path, s)`, at the arc lengths `s` | one record per `s`: `position`, `tangent`, `bishop_e1`, `bishop_e2`, `curvature_vector`, `curvature`, `geometric_torsion`, and `spin_rate` |
| the same, evenly spaced | `bf.sample_uniform(fiber.path, n=200)` | the same records |
| the centerline, sampled by its turning | `bf.sample_path(fiber.path, 0.0, bf.s_end(fiber.path), fidelity=3.0)` | a record with `samples`, `s_start`, `s_end`, and `n`; each of its `samples` holds `s` and the fields of `bf.sample`'s records but `curvature_vector` |
| one quantity at one point | `bf.curvature`, `bf.geometric_torsion`, `bf.spin_rate`, `bf.spin_phase`, `bf.twist_rate`, or `bf.twist_phase`, each taking `(fiber.path, s)` | a number |
| the arc lengths where the fiber's properties change abruptly | `bf.fiber_breakpoints(fiber)` | a numpy array, in meters |
| a polarization state | `np.asarray(bf.stokes(state))`, `bf.azimuth(state)`, `bf.ellipticity(state)`, for a state such as `bf.JonesVector([Ex, Ey])` | the Stokes parameters ``(S_0, S_1, S_2, S_3)`` as a numpy array; an angle in radians |
| a material or the guided mode against wavelength | `bf.refractive_index(material, λ, T_K)`, `bf.n_phase_eff(cross_section, λ, T_K)`, or `bf.dispersion_parameter(cross_section, λ, T_K)`, called for each wavelength | a number |
| the spread of an uncertain result | the `.particles` of a `bf.mcm.Particles`, or the last axis of an array | a numpy array, one entry per sample |

The total arc length of a path is `bf.s_end(fiber.path)`. A wavelength outside a
material's range of validity raises an error naming the range, and
`bf.dispersion_parameter` evaluates the index a small step either side of its wavelength,
so that step must also lie inside the range.

### A fuller example

The example below samples a coiled fiber and plots its centerline and its curvature, then
sweeps the wavelength across the materials' range of validity and plots the Stokes
parameters of the output polarization, for light launched linearly polarized at 45°.

```python
coil_path = bf.PathModel()
bf.straight_b(coil_path, length=0.3)
bf.helix_b(coil_path, radius=0.05, pitch=0.04, turns=5.0)
bf.straight_b(coil_path, length=0.3)
bf.labframe_b(coil_path, point=(1.6, 0.6, 0.0))
coil_model = bf.FiberModel(coil_path, cross_section=elliptical, T_ref_K=297.15)
coil = bf.solve(coil_model)

s = np.linspace(0.0, bf.s_end(coil.path), 2000)
frames = bf.sample(coil.path, s)
xyz = np.array([frame.position for frame in frames])
kappa = np.array([frame.curvature for frame in frames])

fig = plt.figure(figsize=(10, 4))
ax3d = fig.add_subplot(1, 2, 1, projection="3d")
ax3d.plot(xyz[:, 0], xyz[:, 1], xyz[:, 2])
ax3d.set_aspect("equal")
ax3d.set_xlabel("x (m)")
ax3d.set_ylabel("y (m)")
ax3d.set_zlabel("z (m)")
ax = fig.add_subplot(1, 2, 2)
ax.plot(s, kappa)
ax.set_xlabel("arc length s (m)")
ax.set_ylabel("curvature (1/m)")
plt.show()

wavelengths_m = np.linspace(1310e-9, 1690e-9, 77)
launched = np.array([1.0, 1.0]) / np.sqrt(2.0)
stokes = []
for wavelength_m in wavelengths_m:
    problem = bf.PropagationProblem(coil, wavelength_m, quantities=("J",))
    Ex, Ey = bf.solve(problem).J @ launched
    stokes.append(np.asarray(bf.stokes(bf.JonesVector([Ex, Ey]))))
stokes = np.array(stokes)

fig, ax = plt.subplots(figsize=(6, 4))
for k in (1, 2, 3):
    ax.plot(wavelengths_m * 1e9, stokes[:, k], label=f"S{k}")
ax.set_xlabel("wavelength (nm)")
ax.set_ylabel("normalized Stokes parameter")
ax.legend()
plt.show()
```

A record's arrays are numpy arrays already, so `np.array` stacks them into one array
with a row for each sample.
