---
name: source-links
description: >-
  Add, regenerate or update the links from a paper under publications/ into the Bifrost
  manual and, through it, the Bifrost.jl source: the \src, \eqsrc, \srclink, \srctest,
  \srcdemo, \docapi, \doclink, \docsec and \eqdocsec marks, paper/link-anchors.tex, the
  annotated and journal editions, rendering a paper's PDF, and releasing it. Use it for
  any such task, even when the request is loose, such as "update the code links",
  "annotate this section", "the annotated build is broken" or "build the paper".
---

# Source links

A paper's manuscript has one source: `paper/main.tex` and the files it inputs. Two
editions are built from it. The annotated edition puts a button beside each marked
passage that opens the Bifrost manual where the manual states the passage, or where it
documents the definition that implements it. The journal edition is the same source with
every mark off; it is what goes to the journal. Work on the links by editing that source
directly: never make a second copy of the manuscript, annotated or otherwise.

Read these before you start, and follow them; this skill does not repeat them:

- `publications/demo/README.md`: how a link works, and the table of marks.
- `publications/README.md`: rendering a paper, checking its journal edition, starting a
  paper, and releasing its PDF.
- The paper's `paper/docs-links.md`, if it has one: its decisions where two kinds of mark
  fit, and what the manual does not state; and the paper's `AGENTS.md`, with its content
  rules.

File references below are relative to the paper's folder. Run commands from the repository
root with `pub` set to the publication directory, for example
`pub=publications/2026_julia_release`.

## Four rules

**1. An existing mark is removed only by a human.** Do not delete a mark, change its name
or hint, or comment it out, even when it looks wrong, duplicates another, or stops
resolving. A person may have placed it on purpose, and the file cannot tell you who did.
Moving a mark along with its sentence when the prose is edited is fine. Turning a `\src`
mark into a `\docapi` or `\docsec` mark of the same names is a conversion, not a removal.
If you think a mark should go or change, leave it, say what you found, and ask. Before you
finish, run

    python3 publications/tools/link-anchors.py "$pub" --removed-since REV

Use the revision you started from for `REV`. The check must print nothing but removals
the user asked for in this conversation.

**2. The journal edition must not change.** There a mark expands to nothing, so adding
marks must leave every page of it as it was. This is checked, not assumed: an earlier
version of the macro dropped the kern between a letter and its period and shifted a page
by half a point. After adding or moving marks, run

    publications/tools/journal-compare.sh "$pub" REV

**3. A mark is a claim that this code implements this passage.** Read the definition in
the checkout and compare it with the equation or the sentence before you place the mark.
In your report, separate the targets you compared with the paper from those you matched
by name or docstring only.

**4. Bifrost.jl's source is read-only from a paper.** Never change it as part of work on
a paper; file a Bifrost.jl issue instead. That includes a docstring a mark needs.

## Add marks to a passage

1. Read the passage, then find the definition that implements each equation or algorithm
   (see "Choosing the target") and choose the kind of mark (see "Choosing the kind").
2. Read that definition and compare it with the paper: the terms, the signs, the
   constants. A mismatch is a finding to report, not a reason to pick another target.
3. Check that the target is in the manual. A definition needs a docstring that the manual
   renders; an internal one, whose name begins with an underscore, also needs an entry on
   `docs/src/paper-linked-internals.md`. A missing one is a Bifrost issue (rule 4).
4. Place the mark (see "Writing a mark") and render with `"$pub/paper/tools/render.sh"`.
   Look at the pages you touched: `pdftoppm -png` on the built PDF gives images you can read.
5. Run the two checks of rules 1 and 2.

If `main.tex` holds the journal switch, the commented line `%\def\journaledition{}`,
leave it commented: `render.sh --journal` turns the journal edition on from outside the
file.

## Choosing the kind

The first that fits decides; the paper's `paper/docs-links.md` records the decisions
where two fit.

1. A test or a demonstration: `\srctest` or `\srcdemo`.
2. A physics relation, a model equation, or a method choice: the **section** that states
   it, `\docsec` or `\eqdocsec`, even when the function marked is public. The reader of a
   physics claim wants the derivation and its assumptions, not the signature.
3. A user-facing type, function, preset, default or keyword, where the sentence introduces
   its use: its **docstring**, `\docapi` or, in a figure, `\doclink`.
4. Anything else, and any passage that no section or docstring states, or states
   differently from the code: `\src` or `\eqsrc`, which link the definition's docstring
   entry. Record the gap in `paper/docs-links.md`.

## Choosing the target

- **The code the solve runs.** Follow the call chain from `solve` and mark what is
  executed, not a similar function beside it that the solve never calls. Skip code the
  source labels as legacy or retained.
- **Where the formula is.** Many quantities come as a triple, `_x` (returns the value and
  its ω-derivative), `x` and `x_dω`. The docstring and the arithmetic sit on `_x`, so mark
  that. Underscore-prefixed internals are fine as targets, once the manual lists them.
- **One mark per equation or algorithm,** at the sentence that introduces it. Mark a
  definition a second time only where a later passage states a different fact about it.
- **A figure is the exception.** It may link every name it shows, including names the
  body has already marked: a reader looking at the figure should not have to hunt for the
  sentence that carried the link.
- **Types and workflow objects** (`PathModel`, `FiberModel`, `solve`) are marked at the
  sentence that introduces the object.
- **A test the paper cites as an example** is linked to the one `@testset` that checks
  it, or the most representative one where several do. Read the testset: its title and
  leading comment say what it asserts and which reference it is checked against.
- **Leave unmarked:** table cells and listings (a mark cannot go there), derivations with
  no code behind them, closed-form theory used only as a check, and anything computed by
  a demonstration notebook outside the package.

## Writing a mark

A mark names the definition exactly as it is spelled in the source, Greek letters and all.

- **In a sentence:** `\src{name}`, `\docapi{name}` and `\docsec[label]{name}` go last in
  the sentence, immediately before its period:
  `...up to round-off~\cite{bibkey:iserles2000a}\src{exp_jones_generator}.` The resolver
  rejects an inline mark that is not followed by a period.
- **Under a display equation:** `\eqsrc{name}` or `\eqdocsec[label]{name}` on its own
  line straight after `\end{equation}` or `\end{align}`. It sets the button flush right
  under the equation number.
- **In a TikZ figure:** `\srclink{name}{text}` or `\doclink{name}{text}` wraps text the
  figure already shows, and `text` is what both editions print:
  `\doclink[model::FiberModel]{solve}{solve}(model)`. Link the identifier, not its
  arguments. It adds nothing to the figure and moves nothing, so the journal figure is
  unchanged. `publications/tools/build-figures.sh` exports each TikZ figure as SVG with
  plain text.
- **A test:** `\srctest[title]{file.jl}` names a file under Bifrost.jl's `test/` and a
  fragment of the title of one `@testset` in it:
  `\srctest[zero twist about the tangent]{test_bishop_frame.jl}`. The button reads
  `[test]`. Where the paper lists several tested examples in one sentence, each mark
  follows its own example, before the comma, semicolon or period that closes it, so the
  sentence-end rule does not apply.
- **A demonstration:** `\srcdemo{file.jl}` goes after the last period of the last
  paragraph of each demonstration subsection. In the annotated edition it adds the
  sentence "The demonstration source is [file.jl]." Name the notebooks in the paper's
  `figures/` that make the subsection's figures, separated by commas, and leave out the
  helpers they include. A notebook has a page only if `docs-pages.toml` names it as
  the source of a float.
- **Several names:** separate them with commas and no spaces, `\eqsrc{a,b}`. They share
  one pair of brackets, as do adjacent inline marks.
- **One method of several:** a name with several documented methods needs a hint, as the
  demo's "The marks" says. `var::Type`, `\src[model::FiberModel]{solve}`, picks the
  methods whose signature holds `Type` as a whole word, and `struct` picks the type's own
  docstring. A hint that picks no method, or several, is an error. A hint holds only
  letters, digits, spaces and `_ : . ! , -`, and goes with a single name.
- **A section:** the label is the section's `@id` where it has one, else the slug of its
  heading, as `objects.inv` lists it.
- **Characters:** Greek letters, ∂ and subscript digits are set from the math font. Any
  other non-ASCII character stops the resolver; ask before working around it.

The button shows the name in the body font, teal on a light teal ground, linked; the
brackets and commas around it are plain text. A long name may break after an underscore.
A link in a figure keeps the figure's own font and has no brackets: only the colour and
the ground are added.

## When a mark does not resolve

The render stops before LaTeX and names each mark with its file and line:

- `0 of 1 docstrings match the hint 'struct'`: the hint picks no documented method; the
  candidates follow. Without a hint, `2 of 2 docstrings match`: the name needs one.
- `0 sources named '...' in docs-pages.toml`: the named file must make a listed float.
- `0 sections labelled '...'`: no section or Tests page entry has that label.
  For `\srctest`, the docs build has already stopped on a fragment held by no testset
  title, or by several, in `test/file.jl`.
- `no definition in Bifrost or its submodules`: the name of a `\docsec` is not defined.

A mark that does not resolve in the manual in `docs/build` makes the render build the
manual once more before it stops. After LaTeX, `check-pdf-links.py` fails the render on a
link that does not open its anchor, on a table row the PDF does not link, and on a link to
Bifrost's source on GitHub or to the manual's site outside the base.

## The macros

The marks are `publications/tools/link-marks.tex`, shared with every paper. A change to
them needs a test of both editions of every paper and of `publications/demo`.

## Reporting

State what you marked and where, which targets you compared with the paper and which you
matched by name only, the result of the two checks, and anything left for a human: a mark
you think is wrong, a mark that does not resolve, a passage whose code disagrees with the
paper.
