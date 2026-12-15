# Bifrost papers

## Render a paper

Use Julia 1.12, Python 3.11 or later, TeX Live 2024 or later with LuaLaTeX and
`latexmk`, and Poppler. The [release paper](2026_julia_release/README.md#build-the-paper)
also needs minted 3, TeX Gyre fonts, Tectonic, `rsvg-convert`, and `xmllint`.

To build the release paper, start at the repository root.

```sh
publications/2026_julia_release/paper/tools/render.sh
```

Open `publications/2026_julia_release/paper/build/main.pdf`. Its links open the local
manual, which the renderer builds as needed. Rerun the same command after editing the
paper. It reuses unchanged figures and tables.

Add `--journal` to build the journal PDF without manual links. Add `--rebuild` to
recompute all figures, tables, and manual examples.

For a quick check of LaTeX equations, use `--fast`:

```sh
publications/2026_julia_release/paper/tools/render.sh --fast
```

This rebuilds the bibliography and typesets the PDF with the figures and tables already
on disk. It skips figure generation and conversion, omits the links into the manual,
runs no link checks, and leaves `docs/` untouched. LaTeX reports any missing input.
All modes write to the same `paper/build/main.pdf` inside the publication.

## Release a PDF

Before tagging a release, refresh each paper being published in its own Julia environment.
For the release paper, run this from the repository root.

```sh
julia --project=publications/2026_julia_release \
    -e 'using Pkg; Pkg.resolve(); Pkg.instantiate()'
```

Rebuild the paper with `--rebuild` and verify its figures and tables with those dependency
versions. Commit the updated `Manifest.toml` beside the paper's `Project.toml` before
creating the release tag.

From the pushed release tag, [publish the manual](../docs/README.md#publishing-the-manual)
once for **all papers**. Save a copy of each released `paper/build/main.pdf` before
rendering another edition.
