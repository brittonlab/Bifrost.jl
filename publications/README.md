# Bifrost papers

## Render a paper

Use Julia 1.12, Python 3.11 or later, TeX Live 2024 or later with LuaLaTeX and
`latexmk`, and Poppler. The [release paper](2026_julia_release/README.md#build-the-paper)
also needs minted 3, TeX Gyre fonts, Tectonic, `rsvg-convert`, and `xmllint`.

To build the release paper, start at the repository root.

```sh
cd publications/2026_julia_release
paper/tools/render.sh
```

Open `paper/build/main.pdf`. Its links open the local manual, which the renderer builds
as needed. After editing the text, rerun `paper/tools/render.sh` from the paper’s
directory. It reuses unchanged figures and tables.

| Task | Command |
| --- | --- |
| Build the journal PDF without manual links | `paper/tools/render.sh --journal` |
| Recompute all figures, tables, and manual examples | `paper/tools/render.sh --rebuild` |

Both editions write to `paper/build/main.pdf`.

## Release a PDF

`paper/tools/render.sh --publish` publishes the manual and **all papers** to the live
site. Check the [publishing requirements](../docs/README.md#publishing-the-manual) first.
For a release, run it once from the pushed release tag and save a copy of
`paper/build/main.pdf` before building another edition.
