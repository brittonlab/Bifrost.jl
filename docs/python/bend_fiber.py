# %% [markdown]
# # A bent fiber, from Python
#
# Author a path, realize the fiber, and compute its Jones matrix and differential group
# delay (DGD) at 1550 nm. Run from the repository root with
# `uv run python docs/python/bend_fiber.py`, or open it cell by cell in an editor that
# reads `# %%` cells.

# %%
import math

import matplotlib.pyplot as plt
import numpy as np

import bifrost_py as bf

# %% [markdown]
# Julia names ending in `!` take the suffix `_b`: `straight!` is `straight_b`. A slightly
# elliptical core gives the straight sections birefringence of their own.

# %%
path = bf.PathModel()
bf.straight_b(path, length=1.0, meta=[bf.Nickname("lead-in")])
bf.bend_b(path, radius=2.5, angle=math.pi / 3, meta=[bf.Nickname("60 degree bend")])
bf.straight_b(path, length=0.5, meta=[bf.Nickname("lead-out")])
bf.labframe_b(path, point=(10.0, 3.5, 0.0), min_bend_radius=4.0)

cross_section = bf.SMF28(ellipticity_axis_ratio=1.02)
model = bf.FiberModel(path, cross_section=cross_section, T_ref_K=297.15)
fiber = bf.solve(model)

# %% [markdown]
# A quantity is requested by name, as a string. `J` is a Julia `JonesMatrix`, which
# `np.asarray` copies into a 2×2 numpy array.

# %%
problem = bf.PropagationProblem(fiber, 1550e-9, quantities=("J", "J_dw"))
solution = bf.solve(problem)
print("Jones matrix:\n", solution.J)

dgd_s = bf.solve(bf.PropagationProblem(fiber, 1550e-9, quantities=("dgd",))).dgd
print(f"DGD: {dgd_s * 1e15:.3f} fs")

# %% [markdown]
# The realized fiber stays a Julia object; its path can be sampled and the centerline
# plotted in Python.

# %%
centerline = bf.sample_path(fiber.path, 0.0, bf.s_end(fiber.path), fidelity=3.0)
xyz = np.array([[s.position[i] for i in range(3)] for s in centerline.samples])

fig = plt.figure(figsize=(6, 5))
ax = fig.add_subplot(projection="3d")
ax.plot(xyz[:, 0], xyz[:, 1], xyz[:, 2])
ax.set_xlabel("x (m)")
ax.set_ylabel("y (m)")
ax.set_zlabel("z (m)")
# The path is flat, so z is zero up to rounding; fixed limits keep matplotlib from
# magnifying that rounding into a slope.
ax.set_zlim(-0.5, 0.5)
ax.set_title("Fiber centerline, connector to the lab frame included")
plt.show()
