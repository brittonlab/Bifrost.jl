# Solver benchmarks

GitHub runs the quick tier when a new tag is pushed. To run it manually, choose
**Actions → Benchmark steps → Run workflow**.
To run it locally, use Julia 1.12 from the repository root.

```sh
uv sync --locked
export JULIA_CONDAPKG_BACKEND=Null
export JULIA_PYTHONCALL_EXE="$PWD/.venv/bin/python"
julia --project=test/benchmark -e 'using Pkg; Pkg.instantiate()'
julia -t 2 --project=test/benchmark test/benchmark/run_benchmarks.jl quick
```

The quick tier covers short fibers, spun transit, a route, and uncertain fiber samples.
See the [case definitions](cases.jl) for the full roster, or pass `--help` in place of
`quick` for timing individual cases, auditing accuracy, and recording baselines.

Results go to `out/`. Compare step counts with [the reviewed counts](expected_steps.toml)
and, when a matching bytes baseline exists, compare allocations with it.
After a gate fails, check the output accuracy and explain the change in numerical work
or allocations before recording a new baseline.
