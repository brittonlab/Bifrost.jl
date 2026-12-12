"""bifrost_py: Bifrost, polarization in optical fibers, from Python.

Every name the Julia ``Bifrost`` module exports is reachable here, with Julia's
signatures, defaults, and checks; values convert by type at the boundary. Names are
spelled in ASCII: a Julia ``!`` becomes ``_b`` (``straight_b`` for ``straight!``), Greek
letters are spelled out (``lambda_m`` for ``λ_m``), and ``ω`` is ``w``. A ``Symbol``
argument is passed as a string.

Quick start
===========

From the repository root, ``uv sync``, then::

    import bifrost_py as bf
    import numpy as np

    path = bf.PathModel()
    bf.straight_b(path, length=0.5, meta=[bf.Nickname("lead-in")])
    bf.bend_b(path, radius=0.05, angle=1.5708)
    bf.labframe_b(path)

    model = bf.FiberModel(path, cross_section=bf.SMF28(), T_ref_K=297.15)
    fiber = bf.solve(model)
    solution = bf.solve(bf.PropagationProblem(fiber, 1550e-9, quantities=("J", "J_dw")))
    np.asarray(solution.J).shape     # (2, 2); solution.J is a Julia JonesMatrix

Uncertain inputs come from a ``ParticleGroup``, with distributions from ``bf.dist``::

    group = bf.ParticleGroup()
    bf.newparticle_b(group, "length_m", bf.dist.Uniform(0.9, 1.1))
    draw, length_m = bf.solve(group, nsamples=100)

    uncertain_path = bf.PathModel()
    bf.straight_b(uncertain_path, length=length_m)
    bf.labframe_b(uncertain_path)
    uncertain_model = bf.FiberModel(uncertain_path, cross_section=bf.SMF28(),
                                    T_ref_K=297.15)
    uncertain_fiber = bf.solve(uncertain_model, uncertainty=draw)
    uncertain_solution = bf.solve(bf.PropagationProblem(uncertain_fiber, 1550e-9,
                                                        quantities=("J",)))
    uncertain_solution.J.shape     # (2, 2, 100), the sample axis last
"""

__version__ = "0.1.0"

from .bifrost_py import (start, info, load_plots, forwarded_names, doc, dist, __getattr__)
from . import _mcm as mcm

__all__ = ["start", "info", "load_plots", "forwarded_names", "doc", "dist", "mcm"]


def __dir__():
    """Return the Python API plus, once Julia has started, the Bifrost exports."""
    return sorted(set(__all__) | set(forwarded_names()))
