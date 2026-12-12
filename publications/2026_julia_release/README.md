# Modeling polarization in spun, arbitrarily routed optical fiber with Bifrost.jl

Draft for *Physical Review Applied*. The manuscript starts at [main.tex](paper/main.tex).
From the repository root, enter the publication directory before running the examples.

```sh
cd publications/2026_julia_release
```

## Build the paper

```sh
paper/tools/render.sh
```

By default, the render makes each figure and the SMF-28 table if it is missing or older
than its notebook, builds the manual into `docs/build` at the repository root if that
manual is stale, and always builds the annotated edition, `paper/build/main.pdf`, linked
to the manual in `docs/build`. An option changes that:

- `--journal` builds the journal edition, with no links, and no manual.
- `--figures` rebuilds every figure and the table, and every notebook of the manual.
- `--publish` also rebuilds a figure or the table if it is older than Bifrost's source,
  and publishes the manual with the PDF of every paper, this one's linked to the
  published manual.

[Render a paper](../README.md#render-a-paper) says what each does in full, and
[Check that the journal edition is
unchanged](../README.md#check-that-the-journal-edition-is-unchanged) how to compare the
journal edition with a revision.

The build uses Python 3.11 or later and LuaLaTeX through `latexmk`. Install TeX Live
2024 or later with minted 3 and the TeX Gyre fonts. The APS REVTeX 4.2f files are
bundled in `paper/revtex/`.

Edit the manuscript in [paper/sections/](paper/sections/). Its red TODOs and blue notes
record open questions and author comments. The Julia listings in
[paper/listings/](paper/listings/) are typeset directly from source. After editing a
listing or its caption, check the quoted numbers.

```sh
julia --project=. figures/listings.jl
```

The uncertain-temperature listing draws 200 samples. Its caption quotes the mean and
standard deviation from one run. Either rounded value can differ on a fresh draw and
cause the caption check to exit with an error.

Cite a registry entry as `\cite{bibkey:barlow1981a}`. The renderer generates
`paper/references.bib` from the [citation registry](../../src/utils/refs.bib) and
[paper-local entries](paper/references-local.bib), using the
[journal abbreviations](../../src/utils/refs_abbreviation.toml). Edit those source files
when changing a reference.

## Rebuild figures

The render makes the figures and the SMF-28 table, as [Build the
paper](#build-the-paper) says. Keep hand-made figure sources in [figures/](figures/).

The notebooks in [figures/](figures/) run as Julia scripts in this folder's environment:
[Project.toml](Project.toml) and its committed `Manifest.toml`. It takes Bifrost.jl from
the checkout this folder is in, so the figures and the manual the PDF links to come from
the same commit. To rebuild one figure, run its notebook directly. For example,
`julia figures/spin-thermal.jl` writes `paper/figures/spin-thermal.pdf`.

| Notebook in `figures/` | Output in `paper/figures/` |
|---|---|
| `smf28.jl` | `smf28.pdf` |
| `paddles.jl` | `paddles.pdf` |
| `spin-constant.jl` | `spin-constant-abc.pdf` |
| `spin-sinusoidal.jl` | `spin-sinusoidal.pdf` |
| `spin-pmd.jl` | `spin-pmd.pdf` |
| `spin-thermal.jl` | `spin-thermal.pdf` |
| `spin-bend.jl` | `spin-bend.pdf` |
| `berry.jl` | `berry-paths.svg`, `berry-theta.pdf`, and `berry-omega.pdf` |
| `drift.jl` | `drift-route.svg` and `drift-results.pdf` |
| `route-frame.jl` | `route-frame-final.svg` |
| `connectors.jl` | `connectors.pdf` |

After regenerating an SVG separately, run `../tools/build-figures.sh paper/figures` to
convert it to the PDF included in the paper. The workflow diagram is drawn directly from
[its TikZ source](paper/figures/fiber-workflow.tikz). The script also exports an SVG for
use outside LaTeX. It uses `tectonic`, `pdftocairo`, `xmllint`, `rsvg-convert`, and
`kpsewhich`.

Running `julia figures/smf28_table.jl` writes `paper/sections/smf28-table.tex`.
[demonstrations.tex](paper/sections/demonstrations.tex) inputs it inside the table
environment and supplies the caption and label.

## Pages in the documentation

The documentation's Publications section shows the abstract, the list of figures, and each
figure notebook rendered by Pluto. [docs-pages.toml](docs-pages.toml) names the file that
makes each figure and table; give a new figure or table its entry there.

## Work in Pluto

To explore the effect of temperature on spun fiber, open the notebook in Pluto.

```sh
julia --project=. -e 'using Pluto; Pluto.run(notebook=ARGS[1])' \
    figures/spin-thermal.jl
```

After editing a notebook, check that Pluto can run it and reevaluate its setup and
parameter cells.

```sh
julia --project=. figures/check-pluto.jl figures/spin-thermal.jl
```

Omit the notebook argument to check all figure notebooks. From the repository root,
use `--project=publications/2026_julia_release` and prefix both script paths with
`publications/2026_julia_release/`.

## Post the annotated edition on arXiv

[Post the annotated edition on
arXiv](../README.md#post-the-annotated-edition-on-arxiv) says what the bundle must hold,
and why. For this paper, in the checkout of the release, after step 2 of [Release a
PDF](../README.md#release-a-pdf), from this folder:

1. Assemble the bundle and pack it. Figure paths start at the publication folder, so the
   figures keep the path `paper/figures/` inside the bundle.

   ```sh
   bundle=paper/build/arxiv
   rm -rf $bundle && mkdir -p $bundle/figures $bundle/paper/figures
   cp paper/main.tex paper/build/main.bbl ../tools/link-marks.tex $bundle/
   cp <the copied table> $bundle/link-anchors.tex
   cp -r paper/sections paper/listings paper/build/_minted $bundle/
   cp paper/figures/fiber-workflow.tikz $bundle/figures/
   cp paper/figures/*.pdf $bundle/paper/figures/
   cp "$(kpsewhich minted.sty)" "$(kpsewhich fvextra.sty)" \
     "$(kpsewhich latex2pydata.sty)" $bundle/
   tar -czf paper/build/arxiv.tar.gz -C $bundle .
   ```

2. Compile the packed bundle the way arXiv will, unpacked in a folder of its own, with
   XeLaTeX and no shell escape, and check the links of the PDF. `TEXINPUTS` supplies
   REVTeX to a TeX installation without it; the TeX Live that arXiv runs has REVTeX 4.2f.

   ```sh
   check=paper/build/arxiv-check
   rm -rf $check && mkdir $check && tar -xzf paper/build/arxiv.tar.gz -C $check
   (cd $check && for pass in 1 2 3; do
      TEXINPUTS=../../revtex: xelatex -no-shell-escape -halt-on-error \
        -interaction=batchmode main.tex || break
    done)
   python3 ../tools/check-pdf-links.py $check/main.pdf <the copied table>
   ```

3. At arXiv, start a new submission and upload `paper/build/arxiv.tar.gz`. Choose XeLaTeX
   as the compiler, with `main.tex` as the top-level file. arXiv then shows the log of
   its compile and a preview of its PDF, before anything is public.
4. Download that PDF, check it with
   `python3 ../tools/check-pdf-links.py <the PDF from arXiv> <the copied table>`, and
   complete the submission.
5. Once arXiv announces the paper, record its PDF in [posted.toml](posted.toml), with
   the address `https://arxiv.org/pdf/<arXiv id>v1` and the tag `vX.Y.Z`, and commit it
   on `main`. [Check the posted PDFs](../README.md#check-the-posted-pdfs) says what then
   checks its links.
