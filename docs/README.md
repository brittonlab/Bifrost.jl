# Bifrost manual

## Build

From the repository root, use Julia 1.12 to set up the environment and build the manual.

```sh
julia --project=docs -e 'using Pkg; Pkg.instantiate()'  # first build only
julia --project=docs docs/make.jl
```

Open `docs/build/index.html` in a browser. After edits, rerun the second command.
Unchanged notebooks and examples are reused. Add `--rebuild` to run them all again.

## Publication pages

Rebuild the manual to refresh the **Publications** pages after editing a paper.
To preview the PDF and check its [links](../publications/demo/README.md#the-marks),
[render the paper](../publications/README.md#render-a-paper).

## Publishing the manual

Publishing updates the [live manual](https://brittonlab.github.io/Bifrost.jl-docs/)
and **every paper’s annotated PDF**. You need a clean checkout, a commit pushed to
`origin`, the [paper build tools](../publications/README.md#render-a-paper), and write
access to [Bifrost.jl-docs](https://github.com/brittonlab/Bifrost.jl-docs).

```sh
julia --project=docs docs/make.jl publish
```

To rerun all calculations before publishing, append `--rebuild`.
