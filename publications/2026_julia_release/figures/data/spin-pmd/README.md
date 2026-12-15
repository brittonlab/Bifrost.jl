# The data of Fig. spin-pmd

`big_1.csv`, `big_129.csv`, `big_257.csv`, and `big_385.csv` hold the differential group
delay of 512 spun SMF-28 fibers with random microbends, at 1550 nm and 297.15 K, at
log-spaced lengths to 100 000 sections, about 30 km. [`spin-pmd.jl`](../../spin-pmd.jl)
plots them. Each row gives the fiber `r`, the number of sections, the length in meters, and
the delay in femtoseconds. They were computed with an earlier revision of Bifrost;
Bifrost.jl v1.0.1 reproduces every row of fibers 1, 2, 129, 130, 257, 258, 385 and 386
exactly.

The scripts beside them made them:

- `bigrun.jl` draws fiber `r` from `Xoshiro(1000 + r)`, solves it in chunks, and appends
  its rows to a CSV file;
- `standin2.jl` bends each section in two arcs of the section's mean squared curvature,
  and composes the chunks;
- `literal.jl` holds the constants of the run and the sinusoidal ripple that
  `standin2.jl` builds on; and
- `check_chunks.jl` checks that a chunked solve reproduces a single solve of the same
  fiber.

The steps their comments mention are stages of the study that led to this stand-in;
regenerating the data needs none of them.

To regenerate the data, run one process per file from the repository root,
with the core axis ratio of the figure:

```bash
pub=publications/2026_julia_release
data="$pub/figures/data/spin-pmd"
AXIS_RATIO=1.0045 julia --project="$pub" "$data/bigrun.jl" 1 128 big_1.csv
```

and likewise for fibers 129 to 256, 257 to 384, and 385 to 512. A run keeps the rows
already in its output file and skips their fibers, so a stopped run resumes; write to a
new file, since a file that holds every fiber is left as it is.
