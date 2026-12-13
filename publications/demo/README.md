# Linking a paper to the Bifrost manual

This is not a paper. It is the worked example of how a paper under `publications/` links
to the Bifrost manual: one figure, and one mark of each kind, each on a sentence that is
true. Read it to learn how the links work. It is also the acceptance test of
`publications/tools/` and of a paper's `paper/tools/render.sh`, so render it after
changing either. [publications/README.md](../README.md) holds the procedures common to
every paper.

## See it work

From this folder, run

```sh
paper/tools/render.sh
```

It builds the manual into `docs/build` at the repository root, unless that build is
current, and the demo's annotated edition, `paper/build/main.pdf`, linked to it. Open the
PDF. Each mark is a button, a name in teal on a light ground, such as `[generator_K]`
under the equation. Click it, and the manual opens at the docstring of that method: the
first hop. The docstring's "source" link then opens the definition on GitHub:
the second hop. `paper/tools/render.sh --journal` renders the same file with no buttons,
as a journal prints it. See [Render a paper](../README.md#render-a-paper) for options.

## The mechanism

Every docstring entry Documenter renders holds two things: an `id`, a name-based anchor
that never moves while the definition keeps its name, and listed in the site's
`objects.inv`; and a "source" link to the definition's file and lines at the commit of
that build, recomputed on every build. The PDF embeds only URLs of the first kind, under
the manual's minor-version path: `…/Bifrost.jl-docs/v1.0/api/fiber-path/#` followed by
`Bifrost.FiberPath.generator_K-Tuple{Fiber, Real}`, for one. A reader reaches the source
in two hops, PDF to manual page to GitHub; `v1.0` serves the newest `v1.0.x`, so the
second hop is always current. Every link in an annotated PDF points into the manual at one
base URL; only the manual links to GitHub.

## The marks

`paper/main.tex` inputs `publications/tools/link-marks.tex`, which defines the marks.
Each resolves through the manual's `objects.inv`:

- `\src[xs::StepIndexCrossSection]{generator_K}`: the docstring entry of that method;
- `\eqsrc[Fiber, Real]{generator_K}`, under an equation: that of another method;
- `\docapi{SMF28}`: a docstring entry, as `\src`;
- `\docsec[theory-materials-waveguide]{n_group_eff}`: the section with that label;
- `\srctest[orthonormal over a mixed path]{test_bishop_frame.jl}`: the testset, on the
  paper's Tests page;
- `\srcdemo{hello.jl}` opens the rendered notebook on its own page.
  The resolver finds the paper’s figure list in the inventory and the notebook name
  in [docs-pages.toml](docs-pages.toml).

`\srclink` and `\doclink` link text a TikZ figure shows, and `\eqdocsec` a section under
an equation. A hint picks one documented method: the signature as the inventory lists it,
`Fiber, Real`, or a type in it, `xs::StepIndexCrossSection`. A `\docsec` names the
definition the section describes, which must exist in Bifrost. The docs build writes the
Tests page from the `\srctest` marks, finding each by the title of its `@testset`. A mark
that does not resolve stops the render, naming the mark, its file and its line. The
journal edition (`render.sh --journal`) sets no mark and reads no generated table.

## The checks

A local render links to `file://…/docs/build/…`. A published one, `render.sh --publish`,
links to `https://brittonlab.github.io/Bifrost.jl-docs/<path>/…`, where the path is
`v1.0` for a commit tagged `v1.0.x` and `draft` otherwise (`docs/manual-version.jl`).
After LaTeX, `publications/tools/check-pdf-links.py` opens every link in the PDF into the
manual and fails the render on one that does not land on its anchor, on a row of
`paper/link-anchors.tex` the PDF does not link to, and on a link to Bifrost's source on
GitHub or to the manual's site outside the base; it counts, and does not open, any other
link, such as a DOI. Once the manual is served, check the PDF over HTTPS, from this
folder:

```sh
python3 ../tools/check-pdf-links.py paper/build/main.pdf paper/link-anchors.tex
```
