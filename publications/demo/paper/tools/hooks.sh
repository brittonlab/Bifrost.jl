# The steps of rendering this paper that are its own, which publications/tools/render.sh
# and journal-compare.sh take from this file; publications/tools/render-steps.sh
# describes each hook.

# The demo's one generated input, its figure.
paper_inputs() {
  render_notebook hello figures/hello.pdf
}
