#!/usr/bin/env bash
# Regenerate the figure files of a paper's paper/figures folder that are built from other
# files in it.
#
# Usage: publications/tools/build-figures.sh FIGURES [--rebuild]
#
#   *.tikz -> *.svg   The paper inputs a TikZ figure directly. Its .svg is a copy for use
#                     outside LaTeX.
#   *.svg  -> *.pdf   The notebooks generate these SVGs for conversion to PDF.
#                     Keep hand-made figure sources in the publication’s figures/ folder.
#
# The first step needs tectonic and pdftocairo (poppler). The second needs rsvg-convert
# (librsvg) and TeX Live's tex-gyre fonts. Both need xmllint.
set -euo pipefail
tools=$(cd "$(dirname "$0")" && pwd)
if [[ $# == 1 || ( $# == 2 && $2 == --rebuild ) ]]; then
    exec "${JULIA_BIN:-julia}" --startup-file=no "$tools/figure-cache.jl" convert "$@"
fi
[[ $# == 3 && $2 == --convert ]] || exit 2
cd "${1:?usage: build-figures.sh FIGURES, the paper/figures folder of a paper}"

work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cp "$tools/link-marks.tex" "$work/"
if [[ $3 == *.tikz ]]; then
    tikz=$3
    stem=${tikz%.tikz}
    cp "$tikz" "$work/"
    # The paper's text fonts: Latin Modern in the T1 encoding. Outside the paper a link
    # into the Bifrost manual is just its text: the marks of the journal edition.
    printf '%s\n' '\documentclass[tikz,border=3pt]{standalone}' \
        '\usepackage[T1]{fontenc}' '\usepackage{lmodern}' \
        '\def\journaledition{}' '\input{link-marks}' \
        '\begin{document}' "\\input{$tikz}" '\end{document}' > "$work/$stem.tex"
    if ! (cd "$work" && tectonic -X compile "$stem.tex") > "$work/$stem.log" 2>&1; then
        cat "$work/$stem.log" >&2
        exit 1
    fi
    pdftocairo -svg "$work/$stem.pdf" "$stem.svg"
    xmllint --noout "$stem.svg"                  # SVGs must be well-formed XML
    echo "built $stem.svg"
    exit 0
fi

# Let librsvg find the TeX fonts even when Fontconfig has no system entry for them.
font=$(kpsewhich texgyreheros-regular.otf)
ln -s "$(dirname "$font")" "$work/fonts"
cat > "$work/fonts.conf" <<'XML'
<fontconfig>
  <dir prefix="relative">fonts</dir>
  <cachedir prefix="xdg">fontconfig</cachedir>
</fontconfig>
XML

svg=$3
xmllint --noout "$svg"
XDG_CACHE_HOME="$work/cache" FONTCONFIG_FILE="$work/fonts.conf" \
    rsvg-convert -f pdf -o "${svg%.svg}.pdf" "$svg"
echo "built ${svg%.svg}.pdf"
