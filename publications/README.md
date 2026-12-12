# Papers about Bifrost

This folder holds the papers about Bifrost whose source is in this repository, one folder
each; `tools/`, what they share; and `demo/`, the worked example of how a paper's PDF
links to the Bifrost manual. [demo/README.md](demo/README.md) explains how those links
work and the marks that make them; read it first. This file holds the procedures common
to every paper. Each command runs from the paper's folder, `publications/<paper>`.

## Render a paper

`paper/tools/render.sh` renders `paper/main.tex` to `paper/build/main.pdf` with LuaLaTeX,
through `latexmk`. With no option, it does everything locally:

1. It makes each generated input, a figure or a table, that is missing or older than the
   notebook that makes it. Of the others, it counts those older than Bifrost's source,
   `src/` and `ext/`, and says how many there are, without rebuilding them.
2. It builds the manual into `docs/build` at the repository root, with
   `docs/make.jl reuse-notebooks`, when that manual is stale, and says in one line why it
   built it or did not. The manual is stale when it was built to be served, when a file it
   is built from changed since its build, or when a mark of the paper does not resolve in
   it. `docs/manual-record.jl` lists the files the manual is built from. A paper's own
   text is not among them, so after an edit of the text the manual's page of the paper,
   which shows the abstract, may lag.
3. It builds the PDF from `main.tex` as it stands: the annotated edition, linked to the
   manual in `docs/build` by `file://` links, a preview that shows uncommitted edits. It
   then opens every link of the PDF, and fails on one that does not land on its anchor.

The render reports each phase and each of its steps as it runs. What the tools print
goes to `paper/build/inputs.log`, `paper/build/render.log` and `paper/docs-build.log`,
and the end of the log of a step that fails is shown. Each option changes the default as
follows:

- `--journal` builds the journal edition, the same `main.tex` with every mark off, and no
  manual.
- `--figures` rebuilds every generated input, and builds the manual with every notebook
  rendered again. It may accompany either of the others.
- `--publish` also makes again each generated input older than Bifrost's source. It
  builds the manual as the site serves it, keeping the pages of unchanged notebooks, and
  publishes it with the annotated edition of every paper, by
  `docs/make.jl publish reuse-notebooks`, to `BIFROST_DOCS_REMOTE`, by default the public
  Bifrost.jl-docs. Each PDF links to the published manual,
  `https://brittonlab.github.io/Bifrost.jl-docs/vX.Y/` on a commit tagged `vX.Y.Z` and
  `…/draft/` otherwise, has each link checked against the build, and is published beside
  its paper's page, as [Publishing the manual](../docs/README.md#publishing-the-manual)
  says. This paper's `paper/build/main.pdf` is then the PDF published. It needs a
  checkout with no uncommitted changes, and write access to the remote. Publish only when
  a release asks for it.

`paper/tools/render.sh --help` gives the same account; `tools/render.sh` does the work.

## Check that the journal edition is unchanged

A mark sets nothing in the journal edition, so adding or moving marks must leave every
page of it as it was. Compare it with that of the revision you started from:

```sh
../tools/journal-compare.sh . <revision>
```

It renders the journal edition of the working tree and that of the revision, with the
revision's own marks and bibliography, compares them page by page, and exits non-zero if
a page differs. To check that a mark was removed only by a person, run
`python3 ../tools/link-anchors.py . --removed-since <revision>`, which lists each mark the
paper has lost.

## Start a new paper

Copy `demo/` to `publications/<paper>`, then:

- `Project.toml` takes Bifrost from the checkout, `[sources] Bifrost = {path = "../.."}`;
  add the packages the figures need, and commit the `Manifest.toml`.
- Each figure is a Pluto notebook in `figures/`, set up as `figures/hello.jl` is: its
  setup cell includes `../../tools/headless.jl` before it loads a package.
- `docs-pages.toml` gives the navigation name and status of the paper's pages, and names
  the file that makes each figure and table. The docs build writes the paper's pages from
  it, and stops on a float without an entry.
- `docs/src/publications/index.md`, at the repository root, names the paper's title, word
  for word as `\title` gives it, and links its pages; the docs build stops otherwise.
- `paper/tools/render.sh` is the same in every paper. `paper/tools/hooks.sh` holds what
  is the paper's own: `paper_inputs` makes the generated inputs, with `render_notebook`
  for each notebook and `build_figures` for TikZ and SVG figures; `paper_bibliography`
  and `extra_texinputs`, if the paper needs them, add a bibliography step and folders for
  TeX to search. `tools/render-steps.sh` describes each.
- `.gitignore` keeps the generated inputs, `paper/build/` and `paper/link-anchors.tex` out
  of git.

Render it with no option and with `--journal`, and its pages appear in the manual.

## Release a PDF

The annotated edition of a release is the one published with the manual of the commit
tagged `vX.Y.Z`, and is never rebuilt: its links name the manual's `vX.Y/` folder, which
serves the newest `vX.Y.z`. From the paper's folder:

1. Check out the commit tagged `vX.Y.Z`, with no uncommitted changes:
   `git switch --detach vX.Y.Z`, then `git status` shows a clean tree. The tag is pushed
   to `origin`, and the `version` of Bifrost's `Project.toml` at that commit is `X.Y.Z`:
   the render stops when the tag and that version disagree.
2. `paper/tools/render.sh --publish`. It publishes that commit's manual to `vX.Y.Z/` on
   the site, with the annotated edition of every paper, each with every link under
   `https://brittonlab.github.io/Bifrost.jl-docs/vX.Y/` and checked against that manual.
   The released PDF is then at
   `https://brittonlab.github.io/Bifrost.jl-docs/vX.Y.Z/publications/<paper>/<paper>.pdf`,
   an address frozen with the release; the same file under `vX.Y/` and `stable/` follows
   later releases. Copy `paper/build/main.pdf` and `paper/link-anchors.tex` aside: the
   released PDF, and the table of its links.
3. Once the site serves the manual, check the PDF over HTTPS:
   `python3 ../tools/check-pdf-links.py <the copied PDF> <the copied table>`.
4. From the same checkout, `paper/tools/render.sh --journal` renders the journal edition
   to `paper/build/main.pdf`.

A later patch `vX.Y.z` publishes into the same `vX.Y/`, and the links follow by name. So a
patch release must not rename or remove a definition, a section label, a testset title or
a figure notebook a posted PDF links to, or that link opens no anchor. [Check the posted
PDFs](#check-the-posted-pdfs) says how that is caught.

## Post the annotated edition on arXiv

arXiv compiles the source of a paper itself, so the PDF it posts is its own build. The
bundle of source it is given holds the table `link-anchors.tex` copied at the release,
which gives that build the links of the released PDF, and `../tools/link-marks.tex`. arXiv
offers XeLaTeX and no LuaLaTeX, so `main.tex` must compile with XeLaTeX. It runs no
external program, so a paper that typesets listings with minted carries minted's cache;
minted reads only a cache its own version wrote, so the bundle also carries the
`minted.sty`, `fvextra.sty`, and `latex2pydata.sty` of the TeX installation that wrote
it. arXiv serves the source to its readers, with every comment in it. [Post the annotated
edition on arXiv](2026_julia_release/README.md#post-the-annotated-edition-on-arxiv) is
the worked procedure, for the 2026 release paper.

The last step of posting is to record the PDF in the paper's `posted.toml`, with its
address on arXiv, version included, and the release tag it was built from, and to commit
that on `main`:

```toml
[[posted]]
pdf = "https://arxiv.org/pdf/<arXiv id>v1"
tag = "vX.Y.Z"
```

A new version on arXiv is a new entry, since the earlier one stays posted.

## Check the posted PDFs

Every publish, `docs/make.jl publish` or a paper's `render.sh --publish`, checks every
link of each PDF that a paper's `posted.toml` records, with
`../tools/check-posted-pdfs.py`. It downloads each PDF and reads the links from it, in two
stages:

- Before the push, each link into the folders the publish rewrites, `vX.Y.z` and `vX.Y`
  for a release, `draft` otherwise, is checked against the manual about to be pushed. A
  link that does not open its anchor stops the publish, and nothing is pushed; the
  message names the paper, the PDF and the link. A link broken on purpose, to a
  definition the release removes, for example, is accepted by naming it in `retired` of
  the PDF's entry: `retired = ["<the link>"]`.
- After the push, every other link is opened: a page of the site, a DOI, through
  doi.org, and any other address. A link that fails, or a PDF that cannot be downloaded,
  is listed, and the publish exits non-zero. The publish did not cause it, and stands.

With no PDF recorded, each stage says so in one line. Either stage runs on its own, as
`python3 ../tools/check-posted-pdfs.py manual --manual DIR --path PATH... RECORD...` or
`… network [--path PATH]... RECORD...`, from the paper's folder.
