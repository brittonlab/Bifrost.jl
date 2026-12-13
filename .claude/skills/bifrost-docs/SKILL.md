---
name: bifrost-docs
description: >
  Write, revise, or audit any documentation in Bifrost: the tutorials, how-to guides,
  reference, and explanation under `docs/src`, Julia docstrings, and comments in the
  source. Use this skill for all documentation work in this repository, and also whenever
  you write or change a docstring or a comment while editing code, even a single line. It
  covers the style for each kind, examples, Pluto notebook pages, figures, citations and
  DOIs, and checking the Documenter build.
---

# Bifrost documentation

The playbook's Documentation section in `AGENTS.md` applies to everything here. This skill
adds what is specific to Bifrost. Each style guide says where it departs from the playbook.

## Four kinds of documentation

Bifrost's documentation follows Diátaxis, whose own pages are in `references/diataxis/`;
start at `start-here.rst`. Each kind serves one need of one reader:

- **Tutorials**: learning-oriented experiences. The reader is learning Bifrost, and learns
  by doing what the page directs.
- **How-to guides**: goal-oriented directions. The reader can use Bifrost and has a goal,
  and the page gives the steps that reach it.
- **Reference**: information-oriented technical description. The reader is at work and
  needs a fact, and the page states it. The API reference is drawn in part from
  docstrings.
- **Explanation**: understanding-oriented discussion. The reader has stepped back to
  understand, and the page discusses why.

Every page under `docs/src` is one of the four kinds, and holds nothing that belongs to
another: what serves a different need is a link to the page of that kind. The one
exception is a landing page, such as Home, which introduces and directs. A docstring is
always reference. `references/documentation-outline.md` says what each section is for and
what it holds. Read it before writing or restructuring a page.

## Style guides

Read the style guide for what you are writing before you write it.

| What you write | Where it lives | Read |
| :--- | :--- | :--- |
| A page | `docs/src` | `references/style/diataxis.md`, and the Diátaxis page on its kind |
| A docstring | above a definition in `src` or `ext` | `references/style/docstrings.md` |
| A source comment | inside the source | `references/style/source-comments.md` |

A source comment is not rendered and serves a developer with the code open, so it belongs
to none of the four kinds.

Notes written for agents, such as `AGENTS.md` and `memories/`, are outside this skill.

### The same subject in each voice

How Bifrost decides that a result is accurate enough:

- Tutorial, in Basic Usage. It has the reader do one step, and says what to notice.

  > We now ask for the delay to a stated accuracy. Enter
  >
  > ```julia
  > solution = solve(problem; budgets = OutputBudgets(J_dw = 1e-18))
  > solution.error_estimates
  > ```
  >
  > The output lists an estimate for each quantity. Notice that each is smaller than its
  > budget.

- How-to guide. It gives the step that reaches the goal, and the fork a reader may meet.

  > To hold the delay to an attosecond, pass the budget to `solve`:
  >
  > ```julia
  > solution = solve(problem; budgets = OutputBudgets(J_dw = 1e-18))
  > ```
  >
  > If the solve stops with a `BudgetNotMetError` because its runs are used up, allow more
  > with `limits = SolveLimits(max_runs = 8)`.

- Explanation, on a Theory page. It explains the idea to someone who has not met it.

  > The tolerances limit the error of each step, not the error of the final result. In
  > practice, a user states the accuracy wanted in the output, such as an angle on the
  > Poincaré sphere. Bifrost then repeats the whole propagation with tighter tolerances
  > until successive results agree to within that accuracy.

- Reference, in a docstring. It says what the call takes and does, with units, and stops.

  ```julia
  """
      OutputBudgets(; J = deg2rad(1), J_dw = 0.1e-15)

  Set the accuracy [`solve`](@ref solve(::PropagationProblem)) must reach in each output.
  `solve` repeats the propagation with tighter integration tolerances until two successive
  results agree within these budgets, for every sample of an uncertain fiber:

    - `J`, in radians, at most π: the rotation angle on the Poincaré sphere between the two
      results' Jones matrices.
    - `J_dw`, in seconds: both the Frobenius norm of the change in `J_dw` and the change in
      DGD.
  """
  ```

- Source comment. It states what must stay true, in the code's own words.

  ```julia
  # Each sample is measured independently. The largest normalized error governs
  # acceptance, so a favorable nominal or first sample cannot hide another lane.
  ```

How two results are compared when they may differ by a common phase:

- Explanation. It gives the physical reason.

  > A phase shared by both polarizations does not change the polarization state, so before
  > comparing the two results, Bifrost multiplies one of them by the overall phase that
  > best matches it to the other.

- Reference, in a docstring. It says what the call returns and links to the function it
  relies on.

  ```julia
  """
      phase_insensitive_error(A, B)

  Return the Frobenius error between two matrices after removing global phase.

  The best common phase is chosen by [`align_global_phase`](@ref).
  """
  ```

- Source comment. It says why the code takes a form a reader would not expect.

  ```julia
  # Under MCM, opnorm of a Particles-entry matrix hits LinearAlgebra code paths
  # that don't lift (e.g. typemax); fall back to a Frobenius norm, which is
  # just arithmetic and lifts elementwise.
  ```

## Rules for all documentation

### Sources of truth

Developers give their care to the source, its tests, and its comments, and documentation
falls behind. Treat each accordingly.

- **The source decides facts.** The code and its tests settle every factual question: a
  name, a signature, a default, a unit, a sign, what a function checks, what it returns.
  Where documentation and the code disagree, fix the documentation.
- **Existing documentation shows what helps a reader.** It records which examples teach,
  which parts of the code are not obvious to a user, and where a human wanted more
  guidance. Read it for that before rewriting.
- **Keep exposition that is already good.** Text that is logical and suited to Bifrost
  stays, once every statement in it is checked against the source.
- **Never supply a justification you cannot trace.** A reason given for an API decision,
  a number, or a convention comes from the code's behavior, its documentation, its
  history, or the user. When no traceable reason exists, flag it to the user instead of
  writing a plausible one. A justification that turns out weak is itself a finding,
  reported plainly.
- **Mark an unresolved passage inline**, as `[[[TODO: what is wrong]]]`, instead of
  leaving it silently. No marker may reach a published page. The build stops while one
  remains on a built page, and lists each. The marker is for a passage you are writing and
  cannot yet settle. Text that is stale is fixed or deleted, as the playbook says, never
  marked.
- **A marker tracked by an issue may be published as a note.** Once an issue states the
  open question so that a reviewer can answer it without the source or the page, and
  quotes the passage, the marker becomes a plain `(TODO: what is wrong)` note. The build
  lets the note through, and the note shows on the page until the issue is closed. The
  note names no issue number; a search for its text finds the issue.

### One name, one meaning

A page, a docstring, or a file gives each concept one name and each symbol one meaning.

### Sentences

- i. **No snippy parentheticals, and none in headings.** A snippy parenthetical is a terse
  gloss standing in for a phrase: "θ_b (same bend eigen-axis)" goes, and "The Bishop
  (relatively-parallel) frame" becomes "The Bishop frame". A list, a short qualifier, or a
  cross-reference is fine: "waste steps (where K varies slowly)", "(see also the frame
  page)".
- ii. **Use transition and completion words, especially in place of colons, and put "and"
  before the last item of a list.** "`spin_phase` is not a birefringence source; rather,
  it is …", not "… source: it is …". A colon stays where what follows illustrates or
  restates the clause before it: "The amplitudes depend on the frame: rotate ``e_1`` and
  ``e_2`` about ``\hat T``, and …".
- iii. **No noun strings or long adjective phrases; spell the phrase out.**
  "Anti-Hermitian-times-i generator" goes; "the propagator across a single period", not
  "the one-period propagator".
- iv. **Use the serial comma**: "bends, twists, and spins".
- v. **Do not paraphrase a formula or a line of code right next to it.** A code comment
  adds what the line does not show, such as units or meaning.
- vi. **Put a comma after an introductory phrase that limits when a statement holds**:
  "For a lossless fiber, K is anti-Hermitian"; "Near μ = 0, the ratio …".
- vii. **Match the modal to the certainty**: "a fixed step length could waste steps", not
  "would", for a consequence that is possible but not certain. A typical situation is a
  possibility too: "a fiber's temperature may drift", not "drifts".
- viii. **Spell units the American way**: "meters".
- ix. **Name a quantity in words, not in math shorthand**: "a term involving this
  torsion", not "a term in τ".
- x. **Name the referent; do not lean on a pronoun**: "for the model's draw", not "for
  their draw"; "a `Fiber` already carries its draw", not "carries its own".

### References to the literature

- **Cite a work by its key in the registry.** Every work Bifrost cites has one BibTeX
  record in `src/utils/refs.bib`. The README and `CITATION.cff` reproduce Bifrost's
  own software DOI from that registry. A key
  is the first author's last name, the year, and a letter that is always present, in
  lowercase ASCII, as in `ulrich1980a`; a second work by the same first author and year
  takes `b`. The name loses its accents, and a letter with no ASCII base is spelled out:
  Sadık gives `sadik2019a`. A citation is the whole phrase `bibkey:ulrich1980a`, so that one search finds
  every use of a work. A source comment or a test writes it raw, as `bibkey:ulrich1980a`,
  and a docstring or a page writes `[bibkey:ulrich1980a](@cite)`. This departs from
  the playbook's `doi:...`.
- **The key is the whole citation.** The registry holds the bibliographic details, so a
  citation stands alone: no author names, title, journal, volume, pages, year, or DOI
  beside it, not even in a running sentence. Write "Bend-stress magnitudes follow
  [bibkey:ulrich1980a](@cite)", not "follow Ulrich, Rashleigh, and Eickhoff", and rewrite
  the sentence as little as it needs to read. A locator inside the work, such as
  "Eq. 15" or "Table II", stays. A name that is not a citation, such as the Bishop frame,
  the Jones matrix, or the Poincaré sphere, stays.
- **No doubled enclosures.** A citation renders with its own brackets, so it never stands
  alone inside parentheses: write "magnitudes follow [bibkey:ulrich1980a](@cite)", not
  "follow ([bibkey:ulrich1980a](@cite))", and the same in a comment. A citation sits in
  parentheses only inside a real parenthetical with other words, as in
  "(∝ κ²; bibkey:ulrich1980a)" or "([bibkey:sakai1982a](@cite), Eqs. 4 and 29)".
  `test/test_references.jl` checks that every token names an entry, that every key has
  this form, and that no DOI stands outside the registry except in its allowlist.
- **Enter a work before you cite it**, as "Adding a work to the registry" below describes.
- **Check that each DOI resolves to the work you mean.** Before you cite a work, resolve
  its DOI link, `https://dx.doi.org/<doi>`, and compare the title, the authors, and the
  year it returns with the work intended, for example with
  `curl -LH "Accept: application/x-bibtex" https://dx.doi.org/<doi>`. A DOI that resolves to
  a different work is an error. A record that lacks a title or authors is checked another
  way or flagged. A URL in place of a DOI is opened and checked the same way. The test
  suite makes no network call, so this check is yours.
- **Check what you cite inside a work.** A section, equation, or page number is checked
  against the work itself, or flagged as unchecked.
- **Flag a reference you cannot verify.** A citation with no catalogue record that you
  checked carries a `[[[TODO]]]` marker until it has one.

#### Adding a work to the registry

Each entry in `src/utils/refs.bib` names its kind in a `kind` field. The kind fixes the
BibTeX entry type and the only fields the entry may hold, besides `kind`; the fields in
bold are required, and "or" means either one. Every other field, such as an abstract,
keywords, a file, a note, a language, a short title, or a copyright, is refused.

| `kind` | Entry type | Fields |
| :--- | :--- | :--- |
| `paper` | `@article` | **author**, **title**, **journal**, volume, number, pages, **year**, doi, issn, eprint, archiveprefix |
| `conference paper` | `@inproceedings` | **author**, **title**, **booktitle**, pages, publisher, **year**, doi, issn |
| `preprint` | `@misc` | **author**, **title**, **year**, **eprint**, **archiveprefix**, primaryclass, doi |
| `book` | `@book` | **author or editor**, **title**, edition, publisher, **year**, isbn, doi |
| `thesis` | `@phdthesis` | **author**, **title**, **school**, **year**, url |
| `report` (a datasheet or a report) | `@techreport` | **author**, **title**, **institution**, number, **year**, url |
| `software` | `@misc` | **author**, **title**, version, **year**, **url or doi** |
| `website` | `@misc` | **author**, **title**, **year**, **url**, urldate |
| `media` | `@misc` | **author**, **title**, **year**, **howpublished**, url |
| `conversation` | `@misc` | **author**, **title**, **year**, month, **howpublished** |

To add a work:

1. Export its BibTeX record from the maintainer's Zotero library, which you only read,
   or, for a work the library does not hold, from the catalogue its DOI resolves to.
   Never write a record from memory.
2. Name its kind, give it the next free key, and scrub the record to the fields of that
   kind, keeping only those a reader needs to find the work: a work with a DOI carries no
   URL, and an ISSN or ISBN beside a DOI adds nothing; a paper keeps its arXiv number, as
   `eprint` and `archiveprefix`. Escape `%` and brace a corporate author, as
   `{Corning Incorporated}`. Name a journal in full, and give a journal new to the
   registry its abbreviation in `src/utils/refs_abbreviation.toml`, which the
   Bibliography page and the papers print.
3. Check its DOI or URL, as above.
4. Run `test/test_references.jl`, and build the documentation to see the entry on the
   Bibliography page.

## Rules for rendered text: pages and docstrings

A page under `docs/src` and a docstring both render on the documentation site, so they
share its mechanics.

- **Math.** Write inline math in double backticks, and display math in a fenced `math`
  block. This form works unchanged in docstrings, pages, and notebook cells.
- **Citations.** Cite as `[bibkey:ulrich1980a](@cite)`. The reader sees "[ulrich1980a]",
  linked to the work's entry on the Bibliography page, which the build makes from the
  registry and which links each entry's DOI as `https://dx.doi.org/<doi>`, except for
  Bifrost's own Zenodo DOI, which links through `https://doi.org/`. Rendered text
  writes no DOI of its own.
- **A reference must land on a rendered page.** ``[`name`](@ref)`` resolves only if `name`
  has a docstring and that docstring is placed on some page under `docs/src`. Check both
  before linking.
- **Link to the method you mean.** Several functions, `solve` among them, have more than
  one documented method, and a bare ``[`solve`](@ref)`` resolves to whichever the build
  finds first. Name the method: ``[`solve`](@ref solve(::PropagationProblem))``.
- **Link an API name at its first mention.** On a page, the first mention of a public name
  links to its entry in the API reference. Later mentions on the same page are
  plain backticks.
- **No source files or issue numbers.** Rendered text never names a source file or an
  issue number. An internal function, one whose name begins with an underscore, may be
  named in a docstring or in a section written for developers, in backticks and without a
  link. A page written for users speaks only of the public API.
- **The name is "Bifrost"**, never "Bifrost.jl".
- **The build is the check.** Build the documentation with
  `docs/render.sh` and read what it reports. An unresolved
  reference, a docstring that reaches no page, and a failing example are each a failure
  to fix, whether the build reports them as errors or as warnings. Build as often as the
  work needs. What the build writes stays out of git, and publishing the documentation is
  the user's step, not part of documentation work.

