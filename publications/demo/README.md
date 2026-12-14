# Linking a paper to the Bifrost manual

This worked example shows how to link equations, text and figures in a PDF to the
Bifrost manual. It includes one figure and one example of each type of link.
Render it after changing `publications/tools/` or a paper’s `paper/tools/render.sh`
to check that the links work.

## See it work

From the repository root, run

```sh
publications/demo/paper/tools/render.sh
```

It builds the manual into `docs/build` at the repository root, unless that build is
current, and the demo's annotated edition,
`publications/demo/paper/build/main.pdf`, linked to it. Open the
PDF. Each mark is a button, a name in teal on a light ground, such as `[generator_K]`
under the equation. Click it, and the manual opens at the docstring of that method: the
first hop. The docstring's "source" link then opens the definition on GitHub:
the second hop. Add `--journal` to the render command to build the journal edition. See [Render a paper](../README.md#render-a-paper) for options.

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

A local PDF links to `file://…/docs/build/…`.
[Publishing the manual](../../docs/README.md#publishing-the-manual) builds a PDF that
links to the [online revision](../../docs/README.md#tags-and-manual-revisions).

After LaTeX, `publications/tools/check-pdf-links.py` opens every link in the PDF into the
manual and fails the render on one that does not land on its anchor, on a row of
`paper/link-anchors.tex` the PDF does not link to, and on a link to Bifrost's source on
GitHub or to the manual's site outside the base; it counts, and does not open, any other
link, such as a DOI. Once the manual is served, check the PDF over HTTPS
from the repository root:

```sh
paper=publications/demo/paper
python3 publications/tools/check-pdf-links.py "$paper/build/main.pdf" \
    "$paper/link-anchors.tex"
```

A paper can link text directly to a benchmark definition, measurement record, or script
with `\filelink{filename}{text}`. Its `docs-pages.toml` lists the downloadable name in
`[source_files]` with its repository-relative path. The manual copies the cited file
from the same checkout as the paper. The journal edition prints the text alone.

Use `\docseclink[label]{name}{text}` to make a phrase open the same manual section as
`\docsec[label]{name}`.
