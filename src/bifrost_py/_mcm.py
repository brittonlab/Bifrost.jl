"""Ensemble values: the samples of one uncertain scalar.

A ``Particles`` passed to any Bifrost function becomes a Julia
``MonteCarloMeasurements.Particles`` holding the same samples in the same order (the
rule lives in ``src/python-rules.jl``). A scalar ensemble Bifrost returns, such as a
value drawn by ``solve(group, nsamples=...)``, comes back as a ``Particles``, so it can
be passed back in unchanged, or after arithmetic, which acts sample by sample.
"""

import numbers
import operator

import numpy as np


class Particles:
    """The samples of one uncertain scalar.

    Sample ``k`` of every ensemble value in one model belongs to the same realization,
    so the order of ``samples`` matters. Arithmetic (``+``, ``-``, ``*``, ``/``, ``**``,
    and negation) acts sample by sample, with a real number or with another
    ``Particles`` of the same size, and returns a ``Particles``. A numpy array is not
    an operand, since it carries no sample alignment.

    Parameters
    ----------
    samples : array-like
        A non-empty 1-D sequence of real numbers, copied as ``float64``.

    Example
    -------
    >>> length_m = bf.mcm.Particles([0.95, 1.0, 1.05])
    >>> length_m.mean
    1.0
    >>> (2 * length_m).particles
    array([1.9, 2. , 2.1])
    """

    # numpy defers to this class's operators, so `ndarray * Particles` raises rather
    # than silently returning a plain array.
    __array_ufunc__ = None

    def __init__(self, samples):
        samples = np.array(samples, dtype=np.float64)
        if samples.ndim != 1 or samples.size == 0:
            raise ValueError("Particles: samples must be a non-empty 1-D array, "
                             f"got shape {samples.shape}")
        self.particles = samples

    @property
    def n(self) -> int:
        """Number of samples."""
        return self.particles.size

    @property
    def mean(self) -> float:
        """Mean of the samples."""
        return float(np.mean(self.particles))

    @property
    def std(self) -> float:
        """Sample standard deviation, dividing by ``n - 1`` as Julia's ``pstd`` does."""
        return float(np.std(self.particles, ddof=1))

    def __array__(self, dtype=None, copy=None):
        return np.asarray(self.particles, dtype=dtype)

    def _operand(self, other):
        if isinstance(other, Particles):
            if other.n != self.n:
                raise ValueError(f"Particles: cannot combine {self.n} samples with "
                                 f"{other.n}; sample k of each must be one realization")
            return other.particles
        return other if isinstance(other, numbers.Real) else NotImplemented

    def _apply(self, op, other, reflected):
        value = self._operand(other)
        if value is NotImplemented:
            return NotImplemented
        return Particles(op(value, self.particles) if reflected
                         else op(self.particles, value))

    def __add__(self, other): return self._apply(operator.add, other, False)
    def __radd__(self, other): return self._apply(operator.add, other, True)
    def __sub__(self, other): return self._apply(operator.sub, other, False)
    def __rsub__(self, other): return self._apply(operator.sub, other, True)
    def __mul__(self, other): return self._apply(operator.mul, other, False)
    def __rmul__(self, other): return self._apply(operator.mul, other, True)
    def __truediv__(self, other): return self._apply(operator.truediv, other, False)
    def __rtruediv__(self, other): return self._apply(operator.truediv, other, True)
    def __pow__(self, other): return self._apply(operator.pow, other, False)
    def __rpow__(self, other): return self._apply(operator.pow, other, True)

    def __neg__(self):
        return Particles(-self.particles)

    def __repr__(self) -> str:
        return f"Particles(n={self.n}, mean={self.mean:.4g}, std={self.std:.4g})"
