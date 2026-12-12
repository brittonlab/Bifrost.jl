# The steps that render.sh and journal-compare.sh, beside this file, share. Each sets
# `paper`, the paper/ folder of a paper under publications/, and sources this file, which
# sources paper/tools/hooks.sh, where the paper defines what is its own:
#
#   paper_inputs                 makes the generated inputs, before the marks resolve,
#                                each a call of one of two helpers, which the render
#                                counts to number its steps:
#                                `render_notebook NAME PRODUCT...` runs the notebook
#                                figures/NAME.jl when a product, relative to paper/, is
#                                missing or stale. build_figures converts the SVG
#                                and TikZ files. Both honor rebuild_figures.
#   paper_bibliography DIR REG   optional; writes DIR/references.bib from REG, the
#                                citation registry refs.bib of the revision rendered
#   extra_texinputs              optional; folders TeX also searches, separated by ":"
#
# Each step reports itself through render-progress.sh; what the tools print goes to
# paper/build/inputs.log and the logs the steps name. LaTeX runs in paper/, with this
# folder, extra_texinputs and the paper's folder in TEXINPUTS. Needs TeX Live 2024 or
# later, Python 3.11 or later, and poppler's pdfinfo.

tools=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
: "${paper:?set paper, the paper/ folder of the paper to render}"
publication=$(dirname "$paper")
root=$(git -C "$paper" rev-parse --show-toplevel)
build="$paper/build"
inputs_log="$build/inputs.log"
# No figure opens a window, whatever the shell sets.
julia=(env -u DISPLAY -u WAYLAND_DISPLAY "${JULIA_BIN:-julia}")
rebuild_figures=false
rebuild_conversions=false
source "$tools/render-progress.sh"
# A step names a file of the paper from the paper's folder, and docs/build from the root.
progress_prefixes=("file://$root/" "$publication/" "$root/")
source "$paper/tools/hooks.sh"

figure_cache=("${julia[@]}" --startup-file=no "$tools/figure-cache.jl")

render_notebook() {
  local name=$1 why=${plan[$1]:?missing notebook in cache plan}
  if [[ $why == cached ]]; then
    step "$name.jl cached"
  else
    step_run "building $name.jl ($why)" "$inputs_log" \
      "${figure_cache[@]}" build "$publication" "$name"
  fi
}

build_figures() {
  local flags=()
  [[ $rebuild_conversions == false ]] || flags+=(--rebuild)
  step_build "converting the figures" "$inputs_log" \
    "$tools/build-figures.sh" "$paper/figures" "${flags[@]}"
}

# make_inputs: set up the paper's environment and make its generated inputs.
make_inputs() {
  local progress_done progress_total
  local steps=0 rows name why
  local -A plan=()
  if declare -F paper_inputs > /dev/null; then
    steps=$(declare -f paper_inputs |
              grep -cE '^[[:space:]]*(render_notebook|build_figures)([[:space:];]|$)')
  fi
  mkdir -p "$build"
  : > "$inputs_log"
  phase "Making the generated inputs" $((steps + 2))
  step_run "setting up the environment" "$inputs_log" "${julia[@]}" \
    --startup-file=no --project="$publication" -e 'using Pkg; Pkg.instantiate()'
  rows=$("${figure_cache[@]}" plan "$publication")
  if [[ -n $rows ]]; then
    while IFS=$'\t' read -r name why; do
      [[ $rebuild_figures == false ]] || why=forced
      plan[$name]=$why
    done <<< "$rows"
  fi
  step "checked notebook inputs and products"
  if declare -F paper_inputs > /dev/null; then
    paper_inputs
  fi
}

# compile TEXT <folder holding main.tex> <as-is|journal> <output folder> <link-marks
# folder>: a step that runs LaTeX, its log <output folder>/render.log. Figure paths start
# at the publication folder. latexmk does not track changes to -usepretex, and both
# editions write main.pdf, so it always runs (-g).
compile() {
  local text=$1
  shift
  mkdir -p "$3"
  : > "$3/render.log"
  progress_log=all step_run "$text" "$3/render.log" _latexmk "$@"
}

_latexmk() {
  local pretex= inputs=".:$4:${extra_texinputs:+$extra_texinputs:}..:"
  [ "$2" = journal ] && pretex='\def\journaledition{}'
  (cd "$1" && TEXINPUTS="$inputs" BSTINPUTS="$inputs" \
     latexmk -g -lualatex -interaction=nonstopmode -halt-on-error -file-line-error \
       -outdir="$3" -usepretex="$pretex" main.tex)
}
