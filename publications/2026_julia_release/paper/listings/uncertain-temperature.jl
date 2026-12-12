using Bifrost, Distributions, Random

group = ParticleGroup()
newparticle!(group, "ΔT_K", Normal(0, 10))
Random.seed!(2026)
draw1, ΔT_K1 = solve(group; nsamples = 200)

path = PathModel()
straight!(path; length = 30.0, meta = [MetaAdd(:T_K, ΔT_K1)])
labframe!(path)
xs = SMF28(ellipticity_axis_ratio = 1.01)
model = FiberModel(path; cross_section = xs, T_ref_K = 268.15)
fiber = solve(model; uncertainty = draw1)
problem = PropagationProblem(fiber, 1550e-9;
      quantities = (:dgd,))
solution = solve(problem)
dgd = solution.dgd
