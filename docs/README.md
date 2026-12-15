# Bifrost manual

## Build

The tutorial uses the paper’s TikZ figure. Building it needs LuaLaTeX with TikZ,
`standalone`, and the TeX Gyre fonts, plus `pdftocairo` and qpdf 11 or later for
its SVG links.

From the repository root, use Julia 1.12 to set up the environment and build the manual.

```sh
julia --project=docs -e 'using Pkg; Pkg.instantiate()'  # first build only
docs/render.sh
```

The default and `--publish` modes build the site and annotated PDFs and check their links, including
external references. A local render checks edits in the working tree. It needs the
[paper build tools](../publications/README.md#render-a-paper) and network access.

The local render deploys to a temporary copy of the documentation repository and
writes the resulting site to `docs/preview/Bifrost.jl-docs/`. This includes the version
selector, the release aliases, and the same HTML and PDFs as a publish of those sources.
Open the `index.html` path printed on the last line. The published navigation uses
directory URLs. When browsing local files, open each directory’s `index.html`. After edits, rerun `docs/render.sh` and refresh the browser.
Unchanged notebooks and examples are reused. Add `--rebuild` to run them all again.
Run `docs/render.sh --help` for all options.

For an editing pass, run `docs/render.sh --fast` and open the printed
`docs/build-fast/index.html` path. It renders the whole manual with the published
page layout, updates changed notebooks and examples, and reuses available paper PDFs.
The PDF reflects its last paper render. External link checks and publication packaging
run on the next full render.

## Publication pages

Rebuild the manual to refresh the **Publications** pages after editing a paper.
To preview the PDF and check its [links](../publications/demo/README.md#the-marks),
[render the paper](../publications/README.md#render-a-paper).

## Publishing the manual

Publishing updates the [live manual](https://brittonlab.github.io/Bifrost.jl-docs/)
and **every paper’s annotated PDF**. Start from a clean checkout of a commit pushed
to `brittonlab/Bifrost.jl` on `origin`. You need the
[paper build tools](../publications/README.md#render-a-paper) and write access to
[Bifrost.jl-docs](https://github.com/brittonlab/Bifrost.jl-docs).

```sh
docs/render.sh --publish
```

The build checks the pages, PDFs, and source links before pushing. Append `--rebuild`
to rerun all calculations first.

## Tags and manual revisions

Pushing a Git tag alone does not update the site. Run the publish command above
from the commit you want to document.

- Without a `vMAJOR.MINOR.PATCH` tag, each publish replaces `draft/`.
- A release tag such as `v1.0.2` puts the manual and annotated PDFs in `v1.0.2/`.
  The PDFs link to `v1.0/`, which follows the newest published patch in that series.

To revise the released manual, publish the next patch, for example `v1.0.3`.
This updates `v1.0/` and preserves `v1.0.2/`. Keep the anchors that earlier PDFs
link to. Publishing `v1.1.0` leaves `v1.0/` unchanged.

The site opens `stable/`, the newest published release, or `draft/` before the first
release.
