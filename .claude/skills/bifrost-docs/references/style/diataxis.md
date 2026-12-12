# Bifrost's Diátaxis style

Bifrost's own rules for a page under `docs/src`. The Diátaxis pages in `../diataxis/` say
what each kind of documentation is and how to write it; this file says how Bifrost applies
each kind, and where Bifrost departs from Diátaxis or from the playbook. The rules in
`../../SKILL.md` for all documentation, and for rendered text, apply as well.
`../documentation-outline.md` says what each section holds.

## Contents

- [The kind comes first](#the-kind-comes-first)
- [Every page](#every-page)
- [Tutorial](#tutorial)
- [How-to guide](#how-to-guide)
- [Reference](#reference)
- [Explanation](#explanation)
- [Departures](#departures)
- [Examples](#examples)
- [Notebooks](#notebooks)
- [Figures](#figures)

## The kind comes first

Name the kind of a page before writing it, and read the Diátaxis page on that kind. The
kind fixes whom the page serves, what form it takes, and what it leaves out.

| Kind | Its reader | wants | Its form |
| :--- | :--- | :--- | :--- |
| Tutorial | is learning Bifrost | to become able to use it | a guided experience the reader carries out |
| How-to guide | can use Bifrost, and has a goal | to reach the goal | the steps that reach it |
| Reference | is at work, and needs a fact | to look it up | description, in a fixed pattern |
| Explanation | has stepped back from the work | to understand | discussion |

A page is one kind. Material that serves another need is a link to the page of that kind,
never a digression: a how-to guide links to Reference for the full list of options and to
Theory for the reason, and holds neither. Where the kind of a page is in doubt,
`../diataxis/compass.rst` settles it with two questions: does the page inform action or
cognition, and does it serve the acquiring of a skill or its application?
`../diataxis/tutorials-how-to.rst` and `../diataxis/reference-explanation.rst` treat the
two pairs most often confused.

Home is a landing page. It introduces Bifrost and directs each reader to a section, and it
is none of the four kinds.

Where `documentation-outline.md` names a reader for a section, the outline governs.

## Every page

These rules hold for a page of any kind.

1. **Give no context the reader lacks**: no codebase history, retired APIs, or issue
   numbers. "The legacy PathBuilder route retains its +z default" and "as issues
   #88/#62/#24 showed" go. The Frenet–Serret frame is introduced as another common
   centerline frame, not as the one the code used to use.
2. **Avoid programming terms and digressions into the implementation, unless well
   motivated.** Most readers are physicists. Bifrost "adds" `ParticleGroup`; it does not
   "introduce a new class, `ParticleGroup`". A page does not define programming terms, and
   the Glossary does not list them.
3. **Give every number and method a visible origin.** It is derived on a Theory page, or
   cited, or linked to the page that derives it. The Gauss–Legendre nodes come from the
   roots of ``P_2``; they are not stated bare. Only an explanation page holds the
   derivation itself; a page of any other kind cites it or links to it.
4. **Use plain physical terms.** Headings and text use physical terms, not the code's
   vocabulary: "Integrating in the rotating frame", not "The material frame". Name the
   physical thing exactly, not a stand-in: "turns with the core's axes", not "turns with
   the glass". When Bifrost leaves something out of a calculation, say where it goes:
   common phases "are calculated separately and left out of the Jones matrix calculation",
   not "Bifrost leaves it out".
5. **A page for users speaks in terms of the API, never of source files or internal
   functions.** A table of source files with a line on each belongs to contributors, not
   on a page for users. A Theory page may link once to the public function that
   implements its math.
6. **"Bifrost" acts, and the reader is addressed in the imperative.** "Bifrost" is for
   design choices and for what the code does: "Bifrost uses this fact", not "we make use
   of this fact". What the reader does is an instruction: "add the distribution of each
   input to a `ParticleGroup`". "We" means one thing in a tutorial and another in
   explanation; each is given under its kind.
7. **Do not number the steps of a procedure.** Give the steps in order, in sentences:
   "add …; then draw …".
8. **Let an example show a distinction instead of stating a negative.** Choose names so
   that distinct things look distinct: the label `"length_m_1"` beside the variable
   `length_m` shows the label is not the variable name, where a sentence saying so would
   only state what is not.

## Tutorial

A tutorial is a learning experience that the writer guides. The writer chooses what the
reader will do, and the reader learns by doing it. Its reader is learning Bifrost, so the
page assumes nothing of Bifrost beyond what the page itself, or Basic Usage before it, has
had the reader do.

1. **Say at the start what the reader will make.** "In this tutorial we will build a coil
   of fiber with an uncertain radius and compute its differential group delay." Say what
   will be made, not what will be learned, and not the plan of the documentation.
2. **The reader does each step.** The page gives one instruction at a time, and every
   step produces something the reader can see.
3. **Show the output of every step, and say what to notice in it.** The reader compares
   the page with their own screen: "The output lists an estimate for each quantity. Notice
   that each is smaller than its budget."
4. **Go from the concrete to the general.** The page stays with this fiber, this call, and
   this result. A general statement comes after the reader has seen an instance of it, if
   it comes at all.
5. **Give one way through.** A tutorial offers no options and no alternatives. Where
   another way exists, a how-to guide holds it.
6. **Hold explanation to one line and a link.** "We end the path with `labframe!` because
   the Jones matrix is reported in laboratory axes", with a link to the page that says
   more. A term the reader has not met gets a clause where it is first used, and not
   again. A worked example includes more than this where its reader needs it, as given
   below.
7. **"We" is the writer and the reader together**: "we now make the radius uncertain". The
   steps themselves stay in the imperative.
8. **A tutorial works every time.** Its examples run in the build, in order, from a fresh
   session, so that a reader who follows the page sees what the page shows.
9. **End by saying what the reader has made**, and where to go next.

How Bifrost's tutorials apply this:

- **Basic Usage teaches the API**, since its reader is already an expert in optical fiber.
- **A worked example is a tutorial built around one physics question.** The reader
  carries it out in the notebook and reaches the answer by doing. It brings several
  features together, since how the parts of Bifrost combine on a real problem is what it
  teaches.
- **A worked example includes the physics its reader needs in order to follow it.** Do not
  remove an explanation from a worked example where its removal would disrupt the flow of
  learning. A physics explanation of moderate length that is referenced from more than one
  place in the documentation is a candidate for a Theory page (or a cross reference to
  where it is best explained in context).
- **Build on Basic Usage without saying so.** A worked example uses what Basic Usage
  taught, and links back where a reader may want a reminder. It does not announce that it
  follows Basic Usage, list what that page built, or describe the plan of the
  documentation. "The page follows the building of a path and the declaring of uncertain
  inputs, which the earlier pages describe" goes: that is the author's reasoning about the
  documentation, not something the reader needs.
- **Judge the flow as a first-time reader.** You may hold every page in context while you
  write. When you judge whether a tutorial builds well, read as its reader does: from the
  start of Basic Usage, in order, knowing nothing that comes later. Everything the page
  uses must have been introduced by then. A worked example cannot be judged this way
  before Basic Usage exists, so write Basic Usage first.

## How-to guide

A how-to guide gives directions to a reader who can already use Bifrost and has a goal.
Its reader has worked through Basic Usage. A how-to guide does not teach, define, or
explain, and it is not read after the other guides: each stands by itself.

1. **The title names the goal, as "How to …"**, and the first sentence says what the guide
   shows.
2. **The goal is the reader's, not the API's.** "How to solve to a stated accuracy", not
   "Using `OutputBudgets`". The API appears as the means to the goal.
3. **The body is the steps that reach the goal**, in order and in the imperative. Where
   the route forks, say on what: "If the solve stops because its runs are used up, raise
   the limit with `SolveLimits`." Where the goal is broad, as "build a path" is, the body
   may instead be a set of smaller goals. Each is then a section under an imperative
   heading, such as "Twist a segment", and holds the steps that reach it.
4. **Start where a reader with the goal starts, and stop when the goal is reached.** A
   guide is not complete; the Reference is.
5. **Leave out what the goal does not need.** The description of the API is a link to its
   entry in the Reference. The reason behind a step is one line and a link to Theory.
6. **Where the goal is to find something out, the steps find it.** Show how a user finds a
   material's range of validity, not just what the range is.
7. **Show the uncertain case where it changes the steps.** Uncertainty is a core
   ingredient of Bifrost, so each guide says what a reader with uncertain inputs does
   differently, as a branch of its steps, and links to the guide on uncertain inputs.
   Where a plot can show the uncertain result, plot it beside the result without
   uncertainty.
8. **A guide's examples are the canonical way to reach its goal**, which the coding skills
   point to rather than restate.

## Reference

Reference describes Bifrost for a reader who is at work and needs a fact. It describes and
only describes. It is consulted and not read through, so each entry stands by itself.

1. **Follow the structure of Bifrost.** The API pages are sorted by component, and an
   entry sits where the structure of the code would lead a reader to look for it.
2. **Keep one pattern.** Entries of one sort have one form: a table for a set of values,
   and a list for a set of names.
3. **State the fact, and link the rest.** A reference page gives the fact, its unit, its
   range, and the error outside that range. How to use it is a link to a how-to guide,
   and why it is so is a link to Theory.
4. **An example in reference illustrates one call**, briefly, and carries no narrative.
5. **A warning belongs here.** A convention that fails silently is stated at the entry it
   governs, as the playbook requires.

How Bifrost's reference applies this:

- **An API page is docstrings.** Prose on the page only orders and introduces them.
- **A reference page is never a notebook.**

## Explanation

Explanation is discussion, for a reader who has stepped back from the work in order to
understand. A Theory page is standalone physics. It derives up to the equation the code
uses, states the structure, and cites the source for coefficients.

Its reader has advanced physics education and has never modeled a fiber. Define what an
advanced physicist may not know (a generator in this sense, the Bishop frame, spinning a
fiber), never standard physics vocabulary. "Physicists call a free choice of this kind a
gauge" goes.

1. **Open with why the reader is there**, in the reader's terms as well as the physics': a
   user may want the effect of uncertain inputs on the observables, not only to account
   for imperfect knowledge.
2. **Give the why with the what.** A method comes with the property that motivates it
   (the Magnus expansion keeps each step unitary); an assumption comes with the case that
   breaks it (a smooth generator, broken at breakpoints).
3. **The idea first, then its name and citation**: what the Magnus terms mean, then
   "Magnus expansion".
4. **The general claim first, then the example**: "The inputs may also have correlations
   among them; for example, …".
5. **Derive only what the argument uses.** A true result the page never uses, like
   ``K^\dagger = -K`` on a page about frames, goes or moves to the page that uses it.
6. **Signpost constantly**: say what each section does and why it is there. A heading like
   "Two optimizations" tells the reader those parts change the cost, not the answer. A
   signpost gives the purpose and points ahead; it does not preview what the next section
   says. "Bifrost uses this fact to optimize the integrator, as described below", not a
   sentence summarizing the optimization.
7. **Name a familiar alternative when the contrast explains a choice, and get the contrast
   right**: "explicit Runge–Kutta methods", not "Runge–Kutta or other numerical methods".
   Familiarity is judged for the reader named above.
8. **"We" derives**: "we transform this away".
9. **Discuss, and do not instruct or list.** A procedure belongs in a how-to guide, and a
   table of names or values in Reference. The page links to them.

## Departures

From Diátaxis:

- **History.** Diátaxis counts history among the things explanation discusses. The
  playbook keeps the history of the code out of all documentation, explanation included.
- **Explanation in a worked example.** Diátaxis holds the explanation in a tutorial to a
  line and a link. A worked example includes the physics its reader needs in order to
  follow it, since removing that would disrupt the flow of learning.

From the playbook:

- **Brevity.** Reference and how-to guides keep the playbook's "Be brief". Explanation is
  exempt from it, and from "prune what an experienced developer already knows". A tutorial
  is exempt in its steps and their output, since its reader is not an experienced one, but
  not in what it explains.
- **"Write what is, not what is not."** Explanation may name a familiar alternative where
  the contrast explains a choice (see [Explanation](#explanation)).

## Examples

- **An example must compute something that depends on what it shows.** Run it and read
  the numbers before keeping it. A result that is trivial, such as an identity Jones
  matrix, a DGD of zero, or a spread of zero, means the example does not show its subject.
  A straight fiber with a circular core has no birefringence, so an example that makes its
  length uncertain and then computes the Jones matrix shows the reader nothing: every
  sample gives the identity. Choose a fiber and an observable on which the feature has a
  visible effect.
- **Every example runs when the docs are built**, as a Documenter `@example` or `@repl`
  block or as a notebook cell, and a failing one fails the build. Read the output the
  build produces, not only its exit status: an example can run and still show nothing.
- **Show output where it carries the point.** A claim such as "`pmean` and `pstd` return
  values close to these" is backed by the values on the page. In a tutorial, the output
  of every step carries the point.
- **A page is one Julia session.** Its examples run in order from a fresh session. A block
  may rely on what earlier blocks on the same page defined, and never on another page.
- **Write example code the way a person would.** It is linear, with one verb to a line
  and no helper functions; where a source of examples hides steps in a helper, write the
  helper's body inline. Names follow the objects in the order a calculation makes them:
  `path`, `model`, `fiber`, `problem`, `solution`. Numbers are SI literals, and a keyword
  carries its unit in its name, as `T_ref_K` does.
- **Hide setup that the reader does not need.** A line that only configures the session,
  such as choosing a plot backend, is hidden from the page with `# hide`, as a notebook
  folds its setup cell. The seed of the random-number generator is setup of this kind: it
  is hidden, and the text does not mention it.
- **An error that an example means to raise is shown as the expected result.** The text
  before the example says that the call stops with an error, so that the reader takes the
  error as the result and not as a fault of the page. The Julia output that follows then
  shows the error message itself: on a page, an `@repl` block prints it. A notebook cell
  that throws stops the build, so in a notebook the cell catches the error and returns
  its message.
- **A plot is the payoff wherever the quantity has a shape.**
- **Examples use `SMF28()`.** Its core is circular by default, so an example that needs
  birefringence gives it an ellipticity.
- **In Basic Usage and the how-to guides, the subject of an example is the use of
  Bifrost.** Physics motivates the example but is not its subject.
- **In a how-to guide, an example does one thing.** It carries out one step toward the
  goal and shows one feature.

## Notebooks

A worked example is a Pluto notebook, and a how-to guide may be one, with its steps as the
cells of the notebook. A notebook serves best where a reader gains from changing values
and seeing the result. Reference pages are never notebooks.

- **Source.** One Pluto `.jl` file per page. The notebook activates the repository's
  `docs/` environment with `Pkg.activate`, which turns off Pluto's own package
  manager, so no manifest is embedded in the file. Before it loads any package, the cell
  includes `publications/tools/headless.jl`, so that no figure opens a window.
- **Setup cells go last, with their code folded.** A folded cell with no output does not
  appear on the rendered page, so the reader never meets configuration before content.
- **Rendering.** The docs build runs each notebook and writes it into the site as static
  HTML, so the page reads without Julia. The page says where the `.jl` file is, and that
  controls such as sliders respond only there. The reader of a worked example carries it
  out, so its page says first how to open the notebook and run it.
- **Text.** Markdown cells follow every rule for a page. A second-level heading starts its
  own cell, so that it becomes a section of the page.

## Figures

Figures are SVG. In examples and demos, favor Bifrost's own plot recipes in
`ext/PlotsRecipesExt.jl`, `plot(fiber)` or `plot(coordinates, samples, :samples)`, over
building a figure by hand with `PlotlyBase`. Use parametric fiber geometry only where
spelling the geometry out would obscure what the example shows.
