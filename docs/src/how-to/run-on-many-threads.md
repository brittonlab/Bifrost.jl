# [How to run on many threads](@id how-to-run-on-many-threads)

This guide shows how to run Bifrost on several threads at once: how to start Julia with
threads, how to solve one fiber at many wavelengths in parallel, and how the realization
of an uncertain fiber uses the threads.

## Start Julia with threads

Start one Julia process with a thread for each core, for example `julia -t auto`. From
Python, start Julia with `bf.start(threads=4)`, as [Python](@ref python) describes. Check
the count with `Threads.nthreads()`:

```@example threads
using Bifrost, Distributions
using Random; Random.seed!(1) # hide
Threads.nthreads()
```

## [Solve at many wavelengths](@id solve-many-wavelengths)

To solve one fiber at many wavelengths, solve each wavelength as a task.

The example solves one small fiber for its differential group delay, the quantity
`:dgd`, at 20 wavelengths; every task reuses the one fiber. The delay needs no
`labframe!`. Without `budgets`, each solve holds the delay to the default of 0.1 fs; pass
`budgets` as in [How to solve to a stated accuracy](@ref
how-to-solve-to-a-stated-accuracy) for a tighter or looser delay. The first solve in a
Julia session compiles, so time a second call.

```@example threads
small_path = PathModel()
straight!(small_path; length = 0.5)
bend!(small_path; radius = 0.03, angle = 2π)
straight!(small_path; length = 0.5)
small_fiber = solve(FiberModel(small_path; cross_section = SMF28(), T_ref_K = 297.15))

wavelengths = range(1500e-9, 1600e-9; length = 20)
tasks = [Threads.@spawn solve(PropagationProblem(small_fiber, wavelength;
                                                 quantities = (:dgd,)))
         for wavelength in wavelengths]
dgd = [fetch(task).dgd for task in tasks]
length(dgd)
```

Fetch the tasks in the order of `wavelengths`, so that the results keep that order.

## Solve an uncertain fiber

`solve(model; uncertainty = draw)` realizes each sample of an uncertain fiber as a task,
so it uses the threads with no change to the call. The solve of a `PropagationProblem`
integrates all the samples together in one task; to spread the propagation over the
threads, solve each wavelength as a task, as above. [How to make inputs
uncertain](@ref how-to-make-inputs-uncertain) covers the draw.

```@example threads
group = ParticleGroup()
newparticle!(group, "axis ratio of the core",
             truncated(Normal(1.010, 0.002); lower = 1.0))
draw, axis_ratio = solve(group; nsamples = 100)

cross_section = SMF28(; ellipticity_axis_ratio = axis_ratio)
uncertain_model = FiberModel(small_path; cross_section = cross_section, T_ref_K = 297.15)
uncertain_fiber = solve(uncertain_model; uncertainty = draw)
tasks = [Threads.@spawn solve(PropagationProblem(uncertain_fiber, wavelength;
                                                 quantities = (:dgd,)))
         for wavelength in wavelengths]
dgd = [fetch(task).dgd for task in tasks]
first(dgd)
```

## What to expect

On a 20-core Arm desktop with ten Cortex-X925 and ten Cortex-A725 cores, Bifrost solved a
17 m fiber at 100 samples, each shifting the temperature of every segment by one draw of
standard deviation 2 K, at 20 wavelengths between 1500 and 1600 nm, one task per
wavelength, asking for the Jones matrix alone. The solve took 6.26 s on 1 thread, 3.19 s on
2, 1.67 s on 4, and 0.56 s on 20, each the fastest of several repeats after compilation.
The efficiency, the speed-up divided by the thread count, was 0.98 on 2 threads, 0.94 on
4, and 0.56 on 20. On 20 threads, a 914 m route with no uncertain input solved 6 times
faster than on 1, and the 100-sample fiber 11 times faster. The gain from 10 to 20 threads
is small because the second ten cores are slower: where the cores are of unequal speed,
more threads than fast cores add little. Expect a different figure on another machine.
