# Modeling polarization in spun, arbitrarily routed optical fiber with Bifrost.jl

Draft for *Physical Review Applied*. The manuscript starts at [main.tex](paper/main.tex).
Run the commands below from the repository root.

## Build the paper

```sh
publications/2026_julia_release/paper/tools/render.sh
```

Open `publications/2026_julia_release/paper/build/main.pdf`.
See [Render a paper](../README.md#render-a-paper) for
prerequisites and the journal edition. This paper includes REVTeX 4.2f in
`paper/revtex/`.

The [linking demo](../demo/README.md) explains each kind of LaTeX mark and shows it
in a working PDF. Render the demo to follow a link from an equation to the manual
and then to the Julia source on GitHub.

Edit the manuscript in [paper/sections/](paper/sections/). Its red TODOs and blue notes
record open questions and author comments. The Julia listings in
[paper/listings/](paper/listings/) are typeset directly from source. After editing a
listing or its caption, check the quoted numbers.

```sh
pub=publications/2026_julia_release
julia --project="$pub" "$pub/figures/listings.jl"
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

The renderer builds the figures and the SMF-28 table. Keep hand-made figure sources
in [figures/](figures/).

The notebooks in [figures/](figures/) run as Julia scripts in this folder's environment:
[Project.toml](Project.toml) and its committed `Manifest.toml`. It takes Bifrost.jl from
the checkout this folder is in, so the figures and the manual the PDF links to come from
the same commit. To rebuild the spin-thermal figure, run its notebook directly.

```sh
julia publications/2026_julia_release/figures/spin-thermal.jl
```

The figure is written to `paper/figures/spin-thermal.pdf` inside the publication.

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

After regenerating an SVG separately, convert it to the PDF included in the paper.

```sh
publications/tools/build-figures.sh publications/2026_julia_release/paper/figures
```

The workflow diagram is drawn directly from
[its TikZ source](paper/figures/fiber-workflow.tikz). The script also exports an SVG for
use outside LaTeX. It uses `tectonic`, `pdftocairo`, `xmllint`, `rsvg-convert`, and
`kpsewhich`.

Running `julia publications/2026_julia_release/figures/smf28_table.jl` writes
`paper/sections/smf28-table.tex` inside the publication.
[demonstrations.tex](paper/sections/demonstrations.tex) inputs it inside the table
environment and supplies the caption and label.

## Pages in the documentation

The documentation's Publications section shows the abstract, the list of figures, and each
figure notebook rendered by Pluto. [docs-pages.toml](docs-pages.toml) names the file that
makes each figure and table; give a new figure or table its entry there.

## Work in Pluto

To explore the effect of temperature on spun fiber, open the notebook in Pluto.

```sh
pub=publications/2026_julia_release
julia --project="$pub" -e 'using Pluto; Pluto.run(notebook=ARGS[1])' \
    "$pub/figures/spin-thermal.jl"
```

After editing a notebook, check that Pluto can run it and reevaluate its setup and
parameter cells.

```sh
pub=publications/2026_julia_release
julia --project="$pub" "$pub/figures/check-pluto.jl" "$pub/figures/spin-thermal.jl"
```

Omit the notebook argument to check all figure notebooks.

## Post the annotated edition on arXiv

After [publishing the release](../README.md#release-a-pdf), save a copy of
`paper/link-anchors.tex` alongside the released PDF. Run the commands below from the root of
the release checkout, with `table` set to the path of that saved copy.

1. Assemble the bundle and pack it. Figure paths start at the publication folder, so the
   figures keep the path `paper/figures/` inside the bundle.

   ```sh
   paper=publications/2026_julia_release/paper
   bundle="$paper/build/arxiv"
   rm -rf $bundle && mkdir -p $bundle/figures $bundle/paper/figures
   cp "$paper/main.tex" "$paper/fonts.tex" "$paper/build/main.bbl" $bundle/
   cp "$paper/bifrost-doi.tex" $bundle/
   cp publications/tools/link-marks.tex $bundle/
   cp "$table" "$bundle/link-anchors.tex"
   cp -r "$paper/sections" "$paper/listings" "$paper/build/_minted" $bundle/
   cp "$paper/figures/fiber-workflow.tikz" $bundle/figures/
   cp "$paper"/figures/*.pdf $bundle/paper/figures/
   cp "$(kpsewhich minted.sty)" "$(kpsewhich fvextra.sty)" \
     "$(kpsewhich latex2pydata.sty)" $bundle/
   tar -czf "$paper/build/arxiv.tar.gz" -C $bundle .
   ```

2. Compile the packed bundle the way arXiv will, unpacked in a folder of its own, with
   XeLaTeX and no shell escape, and check the links of the PDF. `TEXINPUTS` supplies
   REVTeX to a TeX installation without it; the TeX Live that arXiv runs has REVTeX 4.2f.

   ```sh
   check="$paper/build/arxiv-check"
   rm -rf $check && mkdir $check && tar -xzf "$paper/build/arxiv.tar.gz" -C $check
   (cd $check && for pass in 1 2 3; do
      TEXINPUTS=../../revtex: xelatex -no-shell-escape -halt-on-error \
        -interaction=batchmode main.tex || break
    done)
   python3 publications/tools/check-pdf-links.py "$check/main.pdf" "$table"
   ```

3. At arXiv, start a new submission and upload `$paper/build/arxiv.tar.gz`. Choose XeLaTeX
   as the compiler, with `main.tex` as the top-level file. arXiv then shows the log of
   its compile and a preview of its PDF, before anything is public.
4. Download that PDF, check it with
   `python3 publications/tools/check-pdf-links.py PDF TABLE`, using the downloaded PDF and
   the saved link table, and complete the submission.
5. Once arXiv announces the paper, record its PDF in [posted.toml](posted.toml), with
   the address `https://arxiv.org/pdf/<arXiv id>v1` and the tag `vX.Y.Z`, and commit it
   on `main`. Each publish checks the links in the recorded PDFs.
