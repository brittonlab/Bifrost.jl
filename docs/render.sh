#!/usr/bin/env bash
set -euo pipefail

args=()
mode=check
for arg in "$@"; do
  case "$arg" in
    --publish) mode=publish ;;
    --reuse-notebooks) args+=(reuse-notebooks) ;;
    --rebuild) args+=(--rebuild) ;;
    -h|--help)
      cat <<'USAGE'
Usage: docs/render.sh [--publish] [--rebuild | --reuse-notebooks]
       docs/render.sh --help

Full renders check the manual, the annotated PDFs, and external links. A local
build accepts uncommitted edits and prints the full path to the preview’s index.html.

  --publish          Publish the checked manual and PDFs from a clean checkout.
  --rebuild          Rerun all notebooks and examples.
  --reuse-notebooks  Reuse unchanged notebooks and examples (the default).
  -h, --help         Show this help and exit.
USAGE
      exit 0
      ;;
    *)
      echo "docs/render.sh: unknown option '$arg'. Run docs/render.sh --help." >&2
      exit 2
      ;;
  esac
done

cd "$(dirname "${BASH_SOURCE[0]}")/.."
exec "${JULIA_BIN:-julia}" --startup-file=no --project=docs docs/make.jl "$mode" "${args[@]}"
