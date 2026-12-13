#!/usr/bin/env bash
set -euo pipefail

for arg in "$@"; do
  case "$arg" in
    -h|--help)
      cat <<'USAGE'
Usage: docs/render.sh [publish] [--rebuild | reuse-notebooks]
       docs/render.sh -h | --help

Build the local manual, reusing unchanged notebooks and examples. The final line
gives the full path to the manual root. Open index.html in that directory.

  publish          Build and publish the manual and every paper's annotated PDF.
  --rebuild        Rerun all notebooks and examples.
  reuse-notebooks  Reuse unchanged notebooks and examples (the default).
  -h, --help       Show this help and exit.
USAGE
      exit 0
      ;;
  esac
done

cd "$(dirname "${BASH_SOURCE[0]}")/.."
exec "${JULIA_BIN:-julia}" --startup-file=no --project=docs docs/make.jl "$@"
