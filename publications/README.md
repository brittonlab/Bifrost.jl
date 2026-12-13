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

From the pushed release tag, [publish the manual](../docs/README.md#publishing-the-manual)
once for **all papers**. Save a copy of each released `paper/build/main.pdf` before
rendering another edition.
