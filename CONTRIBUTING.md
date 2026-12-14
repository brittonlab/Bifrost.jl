# Contributing to Bifrost

Fixes, tests and reports are welcome. A contribution is licensed under the MIT License,
as [`LICENSE`](LICENSE) states. Report a bug or propose a change in an issue; report a
vulnerability as [`SECURITY.md`](SECURITY.md) says, never in an issue.

## Set up

Fork [brittonlab/Bifrost.jl](https://github.com/brittonlab/Bifrost.jl) on GitHub, and
work in a fresh clone of your fork. A clone of any other copy of Bifrost carries history
that the provenance check refuses.

```bash
git clone https://github.com/<you>/Bifrost.jl.git
cd Bifrost.jl
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=test -e 'using Pkg; Pkg.instantiate()'
uv sync
uv run pre-commit install --install-hooks -t pre-commit -t commit-msg -t pre-push
```

Julia 1.12 and uv are installed as the [README](README.md#installation) says.

## Julia dependencies

The checkout shares one root `Manifest.toml` across all workspace members. Use
`Pkg.instantiate()` for everyday setup. When changing dependencies or compatibility,
commit the affected project file and the resolved root manifest together. Batch routine
upgrades in a monthly dependency PR using the CI Julia version. Update sooner for a
specific fix. Run the full suite against the proposed versions.

Each paper maintains its own [publication environment](publications/README.md#release-a-pdf).

## Test

The four tiers, fastest first:

- smoke, that the package loads: `julia --project=. -e 'using Bifrost'`
- targeted, the test file for the area you change, for example
  `julia --project=test test/test_mcm_correctness.jl`, or for an extension
  `julia --project=test/ext test/ext/runtests.jl`
- full, what CI runs on every pull request to `main`:
  `julia --project=test --threads=auto test/runtests.jl`
- format: none yet

Run the full suite before you open a pull request. The Python API has its own tests:
`uv run pytest test/test_python_api.py`.

## What the hooks and CI refuse

The git hooks check each commit and push, and CI checks the pull request again, so a
skipped hook only moves the refusal to CI.

- A PDF: link to the document instead.
- A file over 1 MB: git keeps every version of it in the history.
- A binary file not listed, with its blob hash, in `tools/binary-allowlist.txt`: each
  binary in the tree is reviewed by name and content.
- A commit whose history is not rooted in that of `main`: no unrelated history may reach
  the repository.
- A missing workspace or publication manifest, or a tracked manifest outside those locations.
- A new Jupyter notebook: write a Pluto notebook (`.jl`) instead.
- A name of an AI assistant in a commit message, a file, a branch name, a commit identity,
  or a pull request's title or description: nothing the repository publishes names one.
  An attribution line for one, such as a `Co-authored-by:` trailer, is stripped from a
  commit message; any other mention is refused.

## Send a change

Open the pull request from a branch of your fork, or, as a collaborator with write
access, from a branch of the repository. Merging preserves each commit and its message
on `main`. Give each commit a clear subject and explain the overall change in the pull
request. GitHub uses its title and description for the merge commit by default.

The test categories every test is tagged with, and the engineering rules a change is
reviewed against, are in [`AGENTS.md`](AGENTS.md).
