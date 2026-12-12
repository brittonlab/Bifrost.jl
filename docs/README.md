# Documentation

The documentation is a website that Documenter builds from `docs/src`. How to write it is
in the `bifrost-docs` skill, `.claude/skills/bifrost-docs/SKILL.md`.

## Build

From the repository root:

```bash
julia --project=docs -e 'using Pkg; Pkg.instantiate()'   # once
julia --project=docs docs/make.jl
```

The site is written to `docs/build`. The build stops on a broken example, a notebook cell
that fails, a citation with no entry in the registry, an HTML comment that a page shows as
text, and a `[[[TODO` marker left on a page. A plain `(TODO: …)` note, tracked by an
issue, passes and shows on the page. A local build names each page by its file,
`api/fiber-path.html`, so that it opens from `docs/build`. A published build, or one with
`CI=true`, has the site's URLs, `api/fiber-path/`. A build ends by writing
`docs/build/manual-record.txt`, from which a paper's render tells whether the manual is
stale.

### Reuse calculations

The manual and the papers reuse calculations by default. To run every notebook and
example, append `--rebuild` to the build or publish command. Each step reports a cache
hit or the reason for running again.

Git ignores `.build-cache/` at the repository root. Each TOML record names the inputs
and outputs of one calculation and their SHA-256 hashes. A missing or changed output
makes that calculation stale. A paper notebook also writes the figures or table for
LaTeX, so the PDF build can use them directly. Editing a paper's prose leaves those
calculations current.

The inline examples of a manual page share a record because one block can use a
variable from another. The record covers the code and block options. Prose, links,
and citations are processed on every manual build. The cache stores the displayed
results, so an example that needs a side effect on every build belongs outside it.

`docs/build-cache.jl` lists the Bifrost layers, helper files, data, and Julia environments
a notebook uses. `docs/example-cache.jl` selects the layers for inline examples. Update
these declarations when a calculation gains a dependency. A change anywhere in a
selected layer reruns its consumers. For a release check or an input outside these
declarations, use `--rebuild`.

## Notebook pages

The worked examples are Pluto notebooks under `docs/src/worked-examples`. `docs/make.jl`
lists them, runs each one, and writes its page and its figures beside it. Those files are
build output, and git ignores them. A notebook's setup cell includes
`publications/tools/headless.jl` before it loads any package, so that no figure opens a
window. To work on a notebook live:

```bash
julia --project=docs -e 'using Pluto; Pluto.run(notebook=ARGS[1])' \
    docs/src/worked-examples/twist-calibration.jl
```

## Publication pages

The Publications section has one page written by hand, `docs/src/publications/index.md`,
which names each paper's title, and pages that `docs/make.jl` writes for each folder under
`publications/` that holds a `docs-pages.toml`, in the order of the folders' names: the
paper's abstract and its figures; its figure notebooks; and, for a paper with `\srctest`
marks, its Tests page. `docs/publication-pages.jl` writes them from the paper's LaTeX
source and from `docs-pages.toml`, which names the file that makes each figure and table.
The build stops on a float the paper holds and `docs-pages.toml` does not, or the reverse,
and on a `\srctest[fragment]{file.jl}` whose fragment is in the title of no `@testset` of
`test/file.jl`, or of several.

A paper's marks link only into the manual, at labels in the site's `objects.inv`, as
`publications/demo/README.md` describes:

- a docstring entry or a section of the manual; an internal definition, one whose name
  begins with an underscore, that a `\src` or `\eqsrc` mark names needs a docstring and an
  entry on `docs/src/paper-linked-internals.md`;
- a test's entry on the Tests page, `<paper>-test-<file stem>-<slug of fragment>`, which
  links the testset's line on GitHub at the commit the manual was built from;
- a notebook's section of the notebooks page, `<paper>-<notebook>`, as in
  `2026_julia_release-spin-thermal`.

Each figure notebook runs in the paper's own environment, and Pluto's static export of
it, with its results, is written to the site. A local build writes each export with
Pluto's frontend inside it, so that it opens from `docs/build` as a file; a published or
CI build writes it with one copy of the frontend beside the pages, so that the site alone
serves it. A notebook that runs writes its export in both forms into
`docs/build-notebooks`, so a local build and a served one each find theirs.

## Publishing the manual

The rendered manual is served from the public
[brittonlab/Bifrost.jl-docs](https://github.com/brittonlab/Bifrost.jl-docs) at
<https://brittonlab.github.io/Bifrost.jl-docs/>. That repository holds only the built
HTML and the papers' PDFs; GitHub Pages serves its `main` branch. To publish the manual of
the current commit, with the annotated PDF of every paper under `publications/`:

```bash
julia --project=docs docs/make.jl publish
```

`docs/publish.sh` does the work, in this order, and a step that fails stops the publish
before anything is pushed:

1. It refuses a checkout with uncommitted changes, and a commit that no branch or tag of
   `origin` contains: every source link on the site points at the commit on GitHub.
2. It builds the manual into `docs/build` as it is published.
3. For each paper, it makes the generated inputs, renders the annotated edition with its
   links at the address the commit's manual is published at, and checks every link of the
   PDF against `docs/build`. Each of its phases names the paper.
4. It checks each link of every posted PDF, as each paper's `posted.toml` records them,
   into the folders the publish rewrites, against `docs/build`: a link the publish would
   break stops it. [Check the posted
   PDFs](../publications/README.md#check-the-posted-pdfs) says more.
5. It puts each PDF into `docs/build` beside the paper's page, at
   `publications/<paper>/<paper>.pdf`, which the page of a published manual links, and
   pushes the site with Documenter's versioned deployment and this machine's git
   credentials, which need write access to Bifrost.jl-docs.

Last, it opens every other link of the posted PDFs over the network. It lists a link that
fails and exits non-zero, and the push stands.

To run all calculations before pushing, use
`julia --project=docs docs/make.jl publish --rebuild`. Each step reports itself as it runs.
What the tools print goes to
`docs/publish.log` and to each paper's own logs. A publish needs, besides the manual's
environment, what each paper's render needs: TeX Live 2024 or later, Python 3.11 or
later, poppler, and the tools its README names; and, once a PDF is posted, access to
arXiv, from which the check downloads it. `BIFROST_DOCS_REMOTE`, a URL or a local
path, names another destination for a rehearsal, and skips the check of `origin`.

The release tag on the commit, a tag of the form `vMAJOR.MINOR.PATCH`, decides where the
manual lands, as `docs/manual-version.jl` computes it:

| Commit | Folder written | Path a link uses |
| :--- | :--- | :--- |
| tagged `v1.0.2` | `v1.0.2/` | `v1.0/` |
| no release tag | `draft/` | `draft/` |

A reader of the site sees these paths, and picks among them in the version menu:

- `stable/`, the newest release;
- `v1.0/`, `v1.1/`, …, the newest patch release of each minor version, so a link into
  `v1.0/` keeps working as `v1.0.1`, `v1.0.2`, … are published;
- `draft/`, the manual of the last untagged commit published.

The site's root redirects to `stable/`, or to `draft/` before any release is published.
`julia --startup-file=no docs/manual-version.jl link` prints the path a link into the
current commit's manual uses.

The published site includes each paper's rendered figure notebooks and its PDF, which the
publish writes and git ignores here: they reach only Bifrost.jl-docs. A paper's
`paper/tools/render.sh --publish` runs the same publish.

## Citations

Every work Bifrost cites has one BibTeX record in `src/utils/refs.bib`, the only file in
the repository that holds a DOI. A key is the first author's last name, the year, and a
letter that is always present, in lowercase ASCII, as in `ulrich1980a`; a second work by
the same first author and year takes `b`. A citation is the whole phrase
`bibkey:ulrich1980a`, so that one search finds every use of a work:

- a source comment or a test writes the raw token, `bibkey:ulrich1980a`;
- a docstring or a page under `docs/src` writes `[bibkey:ulrich1980a](@cite)`, which the
  reader sees as "[ulrich1980a]", linked to the work's entry on the Bibliography page.

`docs/make.jl` builds the Bibliography page from the registry on every build, with the
citation style in `docs/citation-style.jl`, which drops the `bibkey:` prefix from each
label. The form departs from the playbook's `doi:...`. `test/test_references.jl` checks
that every token names an entry, that every key has this form, and that no DOI stands
outside the registry except in its allowlist. The `bifrost-docs` skill holds the full
rules.

## Physics demos

[Physics demos](physics-demos.jl) contains seven runnable experiments on fiber
polarization, material composition, timing, differential group delay, and Raman noise.
The build records a successful Pluto run and checks its inputs on later builds.
From the repository root, open the notebook in Pluto:

```bash
julia --project=docs -e 'using Pluto; Pluto.run(notebook=ARGS[1])' \
    docs/physics-demos.jl
```

[`tools/pluto_export.jl`](../tools/pluto_export.jl) runs it headless and writes an HTML
render.

## Paddle calibration example

`examples/paddle_calibration.jl` uses Optim to find the paddle motor angles that take an
input polarization to a target. From the repository root:

```bash
julia --project=docs docs/examples/paddle_calibration.jl --smoke
```

`--smoke` runs one search and `--all` the complete 32-by-31 search, which can take a long
time. A search reports failure if its final angular error plus the requested propagation
budget exceeds 0.001 rad; an unsuccessful optimization exits with a nonzero status. The
budget estimates propagation convergence and does not include shared upstream model
errors.
