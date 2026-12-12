# %% [markdown]
# # A spun fiber, from Python
#
# Give a bent fiber a sinusoidal spin and compute its differential group delay (DGD) at
# 1550 nm. Run from the repository root with `uv run python docs/python/spun_fiber.py`.

# %%
import math
from types import SimpleNamespace
import matplotlib.pyplot as plt
import numpy as np
import bifrost_py as bf

# %%
path = bf.PathModel()
bf.straight_b(path, length=0.5)
bf.bend_b(path, radius=0.03, angle=math.pi / 2)
bf.straight_b(path, length=0.5)
xs = bf.SMF28(ellipticity_axis_ratio=1.02)

# %% [markdown]
# The spin is a rate in rad/m, here the sinusoid
# `offset + amplitude * sin(wavenumber * s + phase)`, given as a `SimpleNamespace` whose
# fields are in that order.

# %%
spin = SimpleNamespace(offset=0.0, amplitude=50.0,
                       wavenumber=2 * math.pi / 0.1, phase=0.0)
model = bf.FiberModel(path, cross_section=xs, T_ref_K=297.15, spin=spin)

# %%
fiber = bf.solve(model)

dgd = bf.solve(bf.PropagationProblem(fiber, 1550e-9, quantities=("dgd",))).dgd
print(f"DGD: {dgd * 1e15:.3f} fs")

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
ax.set_title("Fiber centerline")
plt.show()
