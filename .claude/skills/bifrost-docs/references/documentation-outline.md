# Bifrost documentation: outline and intent

What each section of the documentation is for and what it holds, as currently planned. How
to write a page is in `style/diataxis.md`. Facts about the code come from the source, never
from this outline.

## Contents

- [Organizing idea](#organizing-idea)
- [Sections, in order](#sections-in-order)
- [The documentation as a whole](#the-documentation-as-a-whole)

## Organizing idea

The documentation is organized by the four kinds in `../SKILL.md`: tutorials, how-to
guides, reference, and explanation. Each page is one kind, except Home, which is a landing
page.

Bifrost consists of several independent components that combine in specific ways, and the
documentation shows it early and often: Home states it, Basic Usage has the reader combine
the components in order, and Architecture and design explains it. Materials and path
geometry stand alone. A cross section depends only on materials. A fiber depends on a cross
section and a path. Propagation depends on all of these, and its output is read by plots
and by functions for particular observables. Bifrost is also built to be extended, and to
let a user inspect the basis of every result; both aims have a section.

Uncertainty is a core ingredient. It enters in Basic Usage, and each how-to guide says
what a reader with uncertain inputs does differently.

## Sections, in order

### 1. Landing page: Home

- **Holds.** What Bifrost does, in about three paragraphs. A short overview of its
  components and how they combine, which links to Architecture and design. One
  sentence pointing to Regime of Operation. Last, a short guide to who each part of the
  documentation is for.

### 2. Tutorial: Basic Usage

- **Teaches the API.** Its reader is already an expert in optical fiber and is learning
  Bifrost.
- **Opens with what the reader will make**, in a sentence, and with a diagram of the
  route: the objects and verbs the reader will call, in the order of calling them.
- **Quick start, first.** The reader enters a short, basic calculation and sees its
  result. It has no uncertainty or other advanced features, and no `labframe!`: the
  connector that `labframe!` appends is far longer than the path a short example authors,
  and would dominate its result. The rest of the page is the next step up.
- **Then one end-to-end calculation, built a step at a time**, short and linear like the
  Quick start. Each step is an instruction, its output, and what to notice in it, with at
  most one line of reason and a link to the how-to guide for that step. By its end the
  reader has done at least these: plotted the path of a fiber; plotted parameters that are
  particles; and swept the wavelength. Further candidates: a preset cross section with core
  ellipticity; `straight!` and `bend!` with a `Nickname`; one uncertain input drawn
  through a `ParticleGroup`; `labframe!`; a `FiberModel` with spin; and a
  `PropagationProblem`.
- **`labframe!` is welcome here**, once the page has had the reader use it.
- **Nothing appears that the reader does not do**, and no step offers an alternative.
- **Ends with what the reader has made**, and with links to the how-to guides and the
  worked examples.

### 3. How-to guides

Directions for a reader who has worked through Basic Usage and now has a goal. Each guide
serves one goal, named in its title, and gives the steps that reach it. Its examples are
the canonical way to reach that goal, which the skills point to. What the goal does not
need moves out: a description of the API to Reference, and the reasons behind it to
Theory. A guide stands by itself; where it starts from the result of another guide, it
links to that guide.

1. **How to build a path.** The goal is a path that follows the route of a fiber. The
   steps compose segments, and add a `rotator!`, spin, or twist where the fiber has one.
   They fork on how the path ends: by `jumpto!` to a global coordinate, or by `labframe!`.
   Further steps label parts with a `Nickname` and apply meta. Examples: segments and a
   `jumpto!` composed, solved, and plotted in 3D; meta applied to geometry, plotted; meta
   applied to the geometry of a path with a fixed endpoint, which gives one solution for
   each meta value; a connector whose route is known only once the path is solved.
2. **How to make inputs uncertain.** The goal is a result that carries the spread of its
   inputs. The steps declare the inputs (`ParticleGroup`, draws, correlation, bounds),
   solve, and read the results (`Particles`, `scalarize`). Examples: uncertain temperature
   and core diameter; a scatter of the particles over index contours; `scalarize` and
   multiple draws. Every other how-to guide links here from the branch of its steps in
   which an input is uncertain.
3. **How to solve to a stated accuracy.** The goal is a result whose accuracy is stated in
   the units of the output. The steps build a `PropagationProblem`, set its
   `OutputBudgets`, and read the solution. They fork on a solve that does not meet its
   budgets.
4. **How to run on many threads.** The goal is a calculation spread over the cores of a
   machine. The steps start Julia with threads and solve each wavelength as a task. They
   fork on an uncertain fiber, whose realization runs its samples as tasks. Examples: one
   fiber at many wavelengths; an uncertain fiber at many wavelengths.
5. **How to compute polarization observables.** The goal is an observable of the light
   that leaves the fiber. The steps fork on whether the observable needs an output basis.
   DGD and common-mode phase need none, and come first; the output state and the other
   observables need `labframe!`. Examples: DGD; DGD and common-mode phase; an observable
   that needs `labframe!`.
6. **How to choose materials and a cross section.** The goal is a cross section that
   matches a real fiber and is valid where it will be used. The steps choose a preset or
   its glasses, and find the range of wavelength and temperature over which the data
   holds. Examples: how a preset's glasses are specified; index against temperature,
   plotted; finding a validity range; a zero-dispersion wavelength.
7. **How to plot a fiber and a result.** The goal is a figure of a fiber or of a computed
   result. The steps fork on what is plotted, and use the plots Bifrost makes
   automatically and `inspect`.
8. **How to compute nonlinear scattering.** The goal is the Raman or Brillouin gain,
   noise, or threshold of a fiber. The steps fork on what the quantity depends on. A
   material property, or an observable defined for a cross section, needs no length. An
   observable such as the backscatter needs a fiber with a length and an input power.

### 4. Tutorial: worked examples

Tutorials for a reader who has done Basic Usage. Each is built around one physics
question, and has the reader answer it by carrying out a calculation in a Pluto notebook.
Each says at its start what the reader will make. A worked example brings many features
together, since how the parts of Bifrost combine on a real problem is what it teaches, and
it gives one way through. It includes the physics that its reader needs in order to follow
it. A physics explanation of moderate length that is referenced from more than one place
in the documentation is a candidate for a Theory page, or for a cross reference to where
it is best explained in context.

First candidates: paddle polarization control, doping from a spec sheet, twist
calibration, the macrobend design chart, what spinning does to a fiber, and Raman noise
when quantum and classical signals share a fiber. The worked example on spinning has the
reader see the effect; the full discussion of why fiber is spun is a candidate for Theory.

### 5. Explanation: Theory

Standalone physics. Each page discusses one topic, derives up to the equation the code
uses, states the structure, and cites the source for coefficients. A Theory page gives no
directions and lists no API; it links to a how-to guide or to the Reference for those.

- **The propagation equation.** From the wave equation to the equation for the Jones
  matrix.
- **Birefringence mechanisms.** Bending, tension on a bend, core ellipticity with thermal
  stress, and twist. For each: the physical cause, the scaling, the axis, and the sign.
  The sign conventions themselves are stated in Conventions.
- **Frames.** Why the Bishop frame, and why geometric torsion adds no term.
- **Materials and waveguide.** The index of the glass against doping, wavelength, and
  temperature, from cited data; the single-mode step-index fiber.
- **Observables.** DGD from the Jones matrix and its frequency derivative; why DGD and
  common-mode phase need no output frame.
- **Numerics.** Why a summed generator rather than a product of pieces, the integrator,
  step doubling, breakpoints, and what the accuracy budgets do and do not promise, with the
  reason for each.

### 6. Reference

- **Regime of Operation.** A contract with the user about where the model holds, stated as
  facts to be consulted. Its reader has used Bifrost, so it uses the terms of the API and
  of the Glossary without introducing them. Each Theory page links here where it makes an
  approximation. The state of Bifrost's internal validation does not belong on it.
  - **Modeled** and **not modeled**, each as a list.
  - **The validity window**, as a table: each condition, with the approximation or data
    range that sets it named in a phrase and linked to the Theory page that explains it.
  - **Code that throws.** The errors Bifrost raises outside its regime, each shown by a
    short example with the error and the debugging information it reports.

  The agents' instructions restate this envelope. The two are kept in agreement.
- **The API pages**, one for each component, listing every public name and drawn in part
  from docstrings. A name that begins with an underscore has no entry. They follow the
  structure of Bifrost and are complete, and so they hold what the how-to guides leave
  out: every meta; which inputs may be uncertain and how samples correspond across them;
  the Jones, Stokes, and Mueller types and the canonical states; and the glasses, the
  preset fibers, and `cross_section_report`.
- **Python.** Which data structures live in Julia and which in Python, described without
  going into the implementation, and the API illustrated by one short example.
- **Conventions.** Units and units in names, the frequency-derivative suffix, the time
  convention, H and V at the ports, and the signs of the birefringence. A convention
  that fails silently is also restated where it is used.
- **Glossary.** Terms a reader from outside the subfield needs, such as DGD, PMD, Jones
  matrix, Bishop frame, and particle: the physics, technical and programming terms that a
  physicist operating Bifrost may not know.
- **Bibliography.** One for all the documentation.

### 7. Publications

- **Overview, a landing page.** Each paper about Bifrost, in the order of its work: its
  citation, with its DOI once it has one, and in under 150 words what the paper is and
  where it stands in the development of Bifrost. A paper whose source is in the repository
  links to its pages.
- **Reference: a paper.** For each paper under `publications/`, its abstract and a list of
  its figures and tables, each with the file that makes it and a link to its notebook.
  Written by the build from the paper's source and its `docs-pages.toml`.
- **Reference: its figure notebooks.** Each figure notebook as Pluto renders it after one
  run, at a stable address the paper's PDF links to.

### 8. Developers

Bifrost is a framework meant to be extended, and this section advertises that intent. It
is written for developers, and its pages are sorted by kind.

- **Explanation: Architecture and design.**
  - **Leads with the components**: which stand alone, which depend on which, and how a
    calculation flows through them, shown as a flowchart labeled by submodule and drawn from
    the module structure in the source.
  - **The design choices and their reasons**, each linking to its Theory page: a continuous
    path and generator; a model distinct from a realized fiber; the Bishop frame;
    uncertainty as values; accuracy targets in output units; a lossless core; breakpoints;
    failing loudly; Python as a thin wrapper.
  - An alternative is named only where a choice's reason needs it.
  - The list of submodules is on the Reference page for the module structure, to which
    this page links.
- **Explanation: Extending Bifrost.** Why and where Bifrost is built to be extended: the
  parts of the architecture that support extension, and the kinds of extension they
  anticipate. The kinds discussed are extensions not yet made, such as ternary glasses
  among the materials, and multi-step or graded-index profiles among the cross sections.
  Also provenance: Bifrost aims to cite the scientific source of every piece of physics it
  contains, for new features as for present ones, so that a user can inspect the basis of
  each result in the codebase itself and need not take it on trust. The page states that
  aim and the reason for it. The recipes, for making an extension and for following a
  result back to its source, are among the how-to guides below.
- **Explanation: the solve workflow.** Its internals, and why they are arranged as they
  are.
- **Explanation: Benchmarks.** How the representative test cases were chosen, each
  stressing a different subsystem. Links to the benchmark harness for its commands.
- **How-to guides: developing.** Setting up to develop; the recipes for extending each
  layer; and how to follow a result back to its scientific source.
- **Reference: the contract for compatibility with uncertain inputs.**
- **Reference: the module structure.** The module dependency diagram, and the submodules,
  one line each on what it owns.
- **Reference: testing.** The categories of test and what each one's expected value draws
  on, and how extensive the suite is, with a coverage figure measured for the revision.

## The documentation as a whole

- **Format.** A website only. There is no PDF build.
- **Notebooks.** The worked examples. A how-to guide may be one as well.
- **Figures.** SVG.
- **Not included.** A Validation page. Observables that involve two fibers, which are
  planned but left out of the documentation for now.
