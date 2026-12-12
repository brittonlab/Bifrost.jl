# Performance harness

The harness times Bifrost's public solve workflow on fixed, seeded fibers, so that a
machine can detect a performance regression against its own history. It is separate from
the test suite, which checks correctness. A run gates on two quantities, each case's
adaptive solver steps and the bytes its timed solve allocates. It reports wall time,
garbage-collector activity, compile time, and output accuracy without gating them.

Every case authors a `PathModel` ending in a physical connector to the lab frame, draws
its uncertain inputs as a bounded, seeded `ParticleGroup`, and solves for output budgets
over ordered wavelengths. The largest case, the target workload, is a spun route of about
10 km with three spools, 100 physical samples, and 20 wavelengths.

## Running the harness

Run benchmarks from the repository root with Julia 1.12, the benchmark environment
in `test/benchmark`, and the repository's locked Python installation (`uv sync --locked`).
In a separate shell, set `JULIA_CONDAPKG_BACKEND=Null`, and set `JULIA_PYTHONCALL_EXE` to
that installation's `.venv/bin/python`.

```sh
julia --project=test/benchmark -e 'using Pkg; Pkg.instantiate()'
julia --project=test/benchmark test/benchmark/test_harness.jl
julia -t 20 --project=test/benchmark test/benchmark/run_benchmarks.jl quick
julia -t 20 --project=test/benchmark test/benchmark/run_benchmarks.jl full
julia -t 20 --project=test/benchmark test/benchmark/run_benchmarks.jl target
julia -t 20 --project=test/benchmark test/benchmark/run_benchmarks.jl case R.route1km.sens
julia -t 20 --project=test/benchmark test/benchmark/run_benchmarks.jl acc full
julia -t 20 --project=test/benchmark test/benchmark/run_profile.jl N.sample.thermal.n100
julia --project=test/benchmark test/benchmark/run_benchmarks.jl compare OLD.toml NEW.toml
julia --project=test/benchmark test/benchmark/run_benchmarks.jl table NEW.toml
julia --project=test/benchmark test/benchmark/run_benchmarks.jl history R.route1km.J
```

If an existing development manifest is missing benchmark dependencies, run
`julia --project=test/benchmark -e 'using Pkg; Pkg.resolve()'` before instantiating.

`quick`, `full`, and `target` time a tier and apply the gates. `case` times one case in
this process, and `acc` runs only the accuracy audits. `run_benchmarks.jl --help` lists
every mode and environment variable. `run_profile.jl` profiles a case's complete solve and
times its realization and retained propagation separately; with `--jet`, it also writes a
report of runtime dispatch.

| File | Holds |
| --- | --- |
| `fixtures.jl` | The deterministic fibers: the route, its spools, conduits, and transits |
| `cases.jl` | The case roster, its groups, and its tiers |
| `physical_cases.jl` | Uncertain inputs, physical models, quantity requests, and public solves |
| `harness.jl` | Timing, the gates, the host fingerprint, worker processes, and records |
| `accuracy.jl` | Output audits against tighter scalar references |
| `run_benchmarks.jl` | The entry point and its modes |
| `run_profile.jl` | A sampled profile of one case |
| `test_harness.jl` | Guardrail tests of the harness itself |
| `expected_steps.toml` | Reviewed step counts per case family |
| `expected_bytes.toml` | Reviewed allocated bytes per case, for one environment |
| `history/` | History records of clean runs, one directory per host |
| `out/` | Every run's full results, ignored by git |

## Cases

The route is about 10 km long. It has three 30 m spools of 25 cm diameter at its start,
middle, and end, a run of tight 90° conduit bends beside each spool, and long transits of
low curvature between them. Its spin period is 12 m, and its core axis ratio is 1.02. Its
parts also make smaller fibers: a route of about 1 km with one spool, a 6.2 m sample slice
with each kind of segment, and spun transit in 105 m units. A separate long ensemble,
about 23 m of bends, helices, straights, and two rotators, is drawn so that every sample
has its own breakpoints.

| Group | Tier | Cases |
| --- | --- | --- |
| A | quick | Four short fibers, straight, bent, helical, and 40 segments of bends, that show what each generator term costs; each requests sensitivities |
| L | quick, full | Spun transit of 105 m, and in `full` of 1050 m, for steps per meter |
| R | quick, full | The 1 km route; `full` adds it with sensitivities and adds the 10 km route |
| N | quick, full | 100-sample slices with thermal or radius uncertainty, and the long ensemble at 1 and 10 samples; `full` adds the 1 km route at 1, 10, and 100 samples, a thermal slice with sensitivities, and the long ensemble at 100 samples |
| W | full | The 1 km route at 1, 5, and 20 wavelengths |
| P | full | The 1 km route and the 100-sample slice at 20 wavelengths, on 1, 2, 4, 10, and 20 threads and split over 2, 4, 10, and 20 processes |
| X | full | Loading Bifrost, authoring a model, and its first solve, in fresh processes |
| T | target | The target workload with each kind of uncertainty, in one process and split over 20 processes |

`full` includes `quick`. A case name gives its group and its fiber, then, where they
apply, its kind of uncertainty, its sample count after `n`, its wavelength count after
`l`, and its thread or process count after `t` or `p`. The P and T cases are sized for a
host with 20 hardware threads, and a case asking for more workers than the host has is
skipped. Physical lengths include the connector and are recorded for every sample, so a
case name describes the route, not an exact rounded length.

## Inputs and outputs

Uncertain inputs are drawn with seed 9131. In a thermal case, each sample shifts the
temperature of every segment by one draw from a normal distribution with a standard
deviation of 2 K, truncated so that the total temperature stays within 200–300 K; the
reference temperature is 297.15 K. A radius case scales each spool's radius by an
independent normal draw with a standard deviation of 0.006, truncated to 0.97–1.03, and
changes the spool's turn count so that its fiber length stays nominal. The model and the
recorded inputs receive the same draw.

The long ensemble draws no random numbers. Sample i takes the shift
1.3 sin(2.1 i + 0.3), which adds that many kelvins to a reference temperature of 250 K
and moves the tension, some straight lengths and bend radii, the spin, and the core
ellipticity with it. Its cases request sensitivities.

A case with one wavelength solves at 1550 nm; more wavelengths are spaced evenly over
1500–1600 nm. Every case solves with `rtol = 1e-9`, the library default. A case requesting
J alone requests `(:J,)`, and a case requesting sensitivities requests
`(:J, :J_dw, :dgd)`. The budgets are 0.25° on the Poincaré sphere for J and 0.1 fs for
J_dw and for DGD.

## What a run measures

A case records three costs:

1. The complete workload: realizing the fiber once, then propagating across all
   wavelengths and assembling the result. Drawing the inputs and authoring the model
   happen before timing.
2. Realization alone, building the fiber from the same model and draw.
3. Retained propagation, solving every wavelength on one realized fiber, including
   snapshots, budget refinement, and result assembly.

A warmup on a cheaper fiber compiles the methods, and one solve of the exact workload
follows. Then three to five timed solves run, stopping after three once 5 s have passed.
The record keeps every wall sample and reports the fastest; its bytes, allocation count,
GC pauses, full sweeps, and compile time come from that fastest solve. Repeated solves
must return identical outputs and step counts, and retained propagation must agree with
the complete workload. BLAS runs on one thread.

A case pinned to a thread count runs in a fresh `julia -t k` process, which spawns one
task per wavelength and fetches the results in wavelength order. A case split over
processes gives each single-thread process a contiguous chunk of wavelengths and the same
seed, and checks each process's draw against the parent's. Every process warms its exact
chunk, and all chunks start each of three trials together. The record takes the fastest
trial's slowest chunk and sums that trial's steps and allocations. Startup, compilation,
drawing, and warmup are timed separately as process setup. Complete solves finish on
every process before retained realization begins, and retained propagation has its own
warmup and start barrier.

Latency cases separate loading the package, authoring the `A.straight` model, and its
first realization and propagation. Authoring does not realize a fiber.

A step is one attempt to propagate across a length of fiber. An accepted step advances
along the fiber. After a rejection, the solver retries from the same position with a
shorter step. The harness sums both counts over every refinement run, interval, and
wavelength. The samples of an uncertain fiber share one step sequence.

When a count moves, compare the realized fiber's breakpoints and the steps per interval.
For example, adding arcs to a lab connector can increase the interval count even when the
authored straight segment stays the same. With the same workload and output budgets,
the step counts and `ns_per_lane_step` help distinguish a change in how much integration
the solver does from a change in its cost per step. Check the output audit before
interpreting fewer steps as an improvement.

## Accuracy

Every case but the latency cases audits its outputs against scalar solves with
`rtol = 1e-11` and `atol = 1e-14`. The audit covers the first, middle, and last
wavelength, at the samples holding the minimum, median, and maximum of every drawn input.
A case requesting sensitivities also audits J_dw and DGD. `acc quick` and `acc full` run
the same audits on selected cases at 1500, 1550, and 1600 nm, without timing. The audits
check convergence and share the numerical kernel; checks against closed forms, measured
data, and independent implementations are in the correctness suite. Accuracy is
reported, not gated, but `compare` gives no timing ratio for a case whose audit exceeds
its budget.

## Gates

A tier run exits with status 1 when a gate fails. It writes its results first, since a
changed count is still that revision's measurement.

The step gate compares each case's steps with `expected_steps.toml`. Cases differing only
in their thread or process count form one family and share an entry. A case's total may
move 2 %, and at least one step (`STEP_TOLERANCE`); a move within that is reported, and a
case with no entry fails. Wall time is not gated.

The bytes gate compares the bytes each case allocates in its fastest timed solve with
`expected_bytes.toml`, keyed by case name, and allows them to move 2 %
(`BYTES_TOLERANCE`). Bytes depend on the Julia version, the package manifest, and the
thread count as well as on the code. The file records those three, and a run in a
different environment reports the bytes gate as not run. A case with no entry fails.

`harness.jl` states the reason for each tolerance. After validating the outputs, write a
baseline deliberately, and state the reason in the commit:

```sh
julia -t 20 --project=test/benchmark test/benchmark/run_benchmarks.jl record-steps full
julia -t 20 --project=test/benchmark test/benchmark/run_benchmarks.jl record-bytes full
julia -t 20 --project=test/benchmark test/benchmark/run_benchmarks.jl record-bytes case R.route1km.J
```

Record bytes again after a Julia or package update. For another host,
`BIFROST_BENCH_EXPECTED_STEPS` and `BIFROST_BENCH_EXPECTED_BYTES` name separate files.
Never rewrite a reviewed baseline to hide an unexpected change in numerical work.

## Records

Every tier run writes its full results to `out/`. A clean run also writes a history
record of each case to `history/<host>/<timestamp>-<revision>-<route>-<tier>.toml`. A
history record keeps enough to detect a regression: what the case is, its wall samples,
its allocations, GC activity, compile time, and steps, and, for each audited error, the
audit row with the largest error relative to its budget. It also keeps digests of the
outputs and of the physical workload, which is the drawn inputs, physical lengths, and
wavelengths. `history_record` in `harness.jl` defines the fields.

A run with `--no-record`, uncommitted changes, `CI=true`, `record-steps`, or
`record-bytes` writes only to `out/`. Commit a history record after the revision it
measured, without amending or relabeling that revision. `BIFROST_BENCH_HOST` gives a
stable host name.

`compare` reads full results and history records alike. It gives no timing ratio when
the host, CPU, Julia version, BLAS threads, packages, or fixture hashes differ, when the
fixture version, physical workload, quantities, budgets, timing scope, or parallelism
differ, or when an audit is missing or over budget. A matched ratio still needs its audit;
equal budgets are requests, not evidence of the accuracy achieved. Jones digests are
comparable within a host and environment, not across architectures. `history` lists one
case across the recorded runs, oldest first, and `table` prints a results file as a
markdown table.

## Older records

Records with `route = "new"` measure the public solves described above. Records with
`route = "old"` run the retired propagation API on the same `physical-v1` inputs. Records
without a `route` predate the physical fixtures: their fibers start along +z without a
connector, their samples are quantiles, and their timing scope differs, so they are not
paired timing baselines. The `new-acceptance` records are untimed numerical
acceptance runs of at most five wavelengths per workload.
