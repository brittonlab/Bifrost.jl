# The Bifrost.jl release paper

This folder holds the Bifrost.jl release paper. Paths below are relative to it, and
commands run from it. The repository's `AGENTS.md` applies here too; where the two
disagree, this file wins for the paper.

- `paper/`: the LaTeX draft for Physical Review Applied (REVTeX 4.2).
- `figures/`: the Pluto notebooks that make the demonstration figures.

The errata for the BIFROST v1 paper and the derivation notes are kept outside this
repository.

## Commands

- **Build the paper:** `paper/tools/render.sh` renders `main.tex` to
  `paper/build/main.pdf` with the four commands of
  [Render a paper](../README.md#render-a-paper): the default, the annotated edition linked
  to the manual in `docs/build`, which it builds when stale; `--journal`; `--figures`;
  and `--publish`, which publishes the manual, with every paper's PDF, to the live site,
  Bifrost.jl-docs. Publish only when the user asks. REVTeX 4.2 comes from
  `paper/revtex/`, since the local TeX Live has none.
- **Demonstration figures:** each comes from a Pluto notebook in `figures/`, listed in
  [Rebuild figures](README.md#rebuild-figures). Run one headless from this folder,
  `julia figures/<name>.jl [output folder]`; it writes into `paper/figures` unless given
  a folder. Keep a notebook's file in the order and format Pluto saves it. Its setup cell
  includes `../tools/headless.jl` before it loads any package, so that no figure opens a
  window. Write its code as the repository's `bifrost-docs` skill asks of examples:
  linear, one verb to a line, no helper functions, a loop only for a sweep. Closed-form
  theory and folded plot code may stay functions. After changing a notebook, check it in
  Pluto with `figures/check-pluto.jl`, as described in
  [Work in Pluto](README.md#work-in-pluto).
- **Code listings:** each listing is a file in `paper/listings/`, typeset with minted as
  it stands. `figures/listings.jl` runs them and checks the numbers their captions quote;
  run it after changing a listing or its caption.
- **Links into the Bifrost manual:** the annotated edition puts a button beside each
  marked passage, linked into the Bifrost manual; the manual's docstring entries link the
  source. For any work on the marks, on `paper/link-anchors.tex`, or on the release of the
  PDF, follow the `source-links` skill, `../.agents/skills/source-links/SKILL.md`;
  `../.claude/skills/` holds a pointer to it. An existing mark is removed only by a human.
- **Julia environment:** `Project.toml` takes Bifrost.jl from the checkout this folder is
  in, and its `Manifest.toml` is committed. The PDF of a release is built once, as
  [Release a PDF](../README.md#release-a-pdf) says.
- **Bibliography:** cite a work by its key in the repository's citation registry,
  `src/utils/refs.bib`: `\cite{bibkey:barlow1981a}`. A new work goes into the registry, as
  the `bifrost-docs` skill says; `paper/references-local.bib` holds only what the registry
  cannot, such as a work in preparation. `render.sh` writes `paper/references.bib` from
  the two before each build: never edit or commit it.
- **Rebuild figures:** `../tools/build-figures.sh paper/figures`. The notebooks generate
  the SVGs and PDFs. Keep hand-made figure sources in `figures/`. The paper inputs the
  workflow diagram directly from `paper/figures/fiber-workflow.tikz`.
- **Documentation pages:** the documentation build writes the paper's pages and renders
  each figure notebook to a static page, from the paper's source and `docs-pages.toml`.
  A new or relabeled figure or table needs its entry there, or the build stops. The
  addresses a PDF can link to are in `docs/README.md` (Publication pages).
- **Local only:** the commands above run on an author's machine. Keep the paper build
  and `listings.jl` out of the repository's CI. In CI, the figure notebooks run only in the
  documentation build.

## Working on author feedback

- **Simple changes:** make straightforward changes right away. These include wording,
  notation, missing definitions, citations, and small restructuring.
- **Changes that need more work:** some changes need a longer discussion, a literature
  search, a calculation, the settlement of an ambiguity, or the correction of a
  substantive error. Track those items in GitHub issues on `brittonlab/Bifrost.jl`.
  Move a manuscript TODO that needs this work to an issue.
- **Bifrost.jl code:** never change Bifrost.jl source as part of work on the paper.
  File a Bifrost.jl issue that makes the case for the change.
- **Questions to the author:** prefix each new question or observation with `qqN`, where
  N is a unique, increasing number.

## Paper content rules

- **No comparison with BIFROST v1.** Frame prior work as models built from fixed-axis
  retarders. v1 may be cited as one example among others.
- **The legacy-code cross-check is not validation.** It was a development aid, so don't
  mention it. Validation means closed-form limits, published measurements and theory,
  independent libraries, and numerics.
- **The Python interface appears only where the authors put it** (the introduction and
  Sec. Software). Don't add to, expand or reword those mentions, and don't mark them.
- **A uniform cross section along the fiber is a scope choice.** Don't present it as a
  limitation.
- **Deferred topics.** Nonlinear scattering and quantum-network applications belong to
  companion papers. No mark links the nonlinear-scattering code.
