# %% [markdown]
# # An uncertain bend radius, from Python
#
# Draw a bend radius from a distribution, propagate every sample at once, and plot the
# spread of the differential group delay (DGD). Run from the repository root with
# `uv run python docs/python/uncertain_bend.py`.

# %%
import math

import matplotlib.pyplot as plt

import bifrost_py as bf

# %% [markdown]
# Register each uncertain input with a `ParticleGroup`, then draw. Distributions come
# from Julia's Distributions package through `bf.dist`. The drawn radius is a
# `bf.mcm.Particles`, holding one sample per realization.

# %%
group = bf.ParticleGroup()
bf.newparticle_b(group, "radius_m", bf.dist.Uniform(0.01, 0.02))
draw, radius_m = bf.solve(group, nsamples=200)
print(radius_m)

# %% [markdown]
# The radius goes into the path like any number. Realizing the model takes the draw, so
# that every sample of the fiber belongs to the same realization of the inputs.

# %%
path = bf.PathModel()
bf.straight_b(path, length=0.1)
bf.bend_b(path, radius=radius_m, angle=math.pi / 2)
bf.straight_b(path, length=0.1)

model = bf.FiberModel(path, cross_section=bf.SMF28(), T_ref_K=297.15)
fiber = bf.solve(model, uncertainty=draw)

solution = bf.solve(bf.PropagationProblem(fiber, 1550e-9, quantities=("dgd",)))
dgd_fs = solution.dgd.particles * 1e15
print(f"DGD: {dgd_fs.mean():.3f} ± {dgd_fs.std():.3f} fs")

# %%
fig, ax = plt.subplots(figsize=(6, 4))
ax.scatter(radius_m.particles * 1e3, dgd_fs, s=8)
ax.set_xlabel("bend radius (mm)")
ax.set_ylabel("DGD (fs)")
ax.set_title("DGD of a quarter-turn bend, one point per sample")
plt.show()
