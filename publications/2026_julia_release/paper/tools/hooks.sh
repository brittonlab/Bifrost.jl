# The steps of rendering this paper that are its own, which publications/tools/render.sh
# and journal-compare.sh take from this file; publications/tools/render-steps.sh
# describes each hook.

# The generated inputs: the SMF-28 table first, since its footnotes hold marks, then the
# figures, and the PDFs and SVG that publications/tools/build-figures.sh converts.
paper_inputs() {
  render_notebook smf28_table sections/smf28-table.tex
  render_notebook smf28 figures/smf28.pdf
  render_notebook paddles figures/paddles.pdf
  render_notebook spin-constant figures/spin-constant-abc.pdf
  render_notebook spin-sinusoidal figures/spin-sinusoidal.pdf
  render_notebook spin-pmd figures/spin-pmd.pdf
  render_notebook spin-thermal figures/spin-thermal.pdf
  render_notebook spin-bend figures/spin-bend.pdf
  render_notebook berry figures/berry-paths.svg figures/berry-theta.pdf \
    figures/berry-omega.pdf
  render_notebook drift figures/drift-route.svg figures/drift-results.pdf
  render_notebook route-frame figures/route-frame-final.svg
  render_notebook connectors figures/connectors.pdf
  build_figures
}

# references.bib: Bifrost's citation registry, its journals abbreviated by the
# refs_abbreviation.toml beside it, then references-local.bib.
paper_bibliography() {
  python3 "$1/tools/gen-references.py" "$2" "$1/references-local.bib" "$1/references.bib"
}

# REVTeX 4.2f, for a TeX installation without it.
extra_texinputs=$paper/revtex
