"""Combine independent measurements, following the Particle Data Group's recipe."""

from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Measurement:
    """Value with statistical and systematic errors; ``*_dn`` are positive magnitudes."""

    label: str
    value: float
    stat_up: float
    stat_dn: float
    syst_up: float = 0.0
    syst_dn: float = 0.0
    source: str = ""

    @property
    def up(self) -> float:
        return float(np.hypot(self.stat_up, self.syst_up))

    @property
    def dn(self) -> float:
        return float(np.hypot(self.stat_dn, self.syst_dn))

    def sigma_towards(self, x: float) -> float:
        """Error on the side facing ``x``; the mean of both sides if x equals the value."""
        if x > self.value:
            return self.up
        if x < self.value:
            return self.dn
        return 0.5 * (self.up + self.dn)


@dataclass(frozen=True)
class Average:
    mean: float
    error: float  # already multiplied by the scale factor
    chi2: float
    ndof: int
    scale: float  # sqrt(chi2/ndof) if above 1, else 1


def weighted_mean(ms: Sequence[Measurement], max_iter: int = 200) -> Average:
    """Inverse-variance mean with asymmetric errors, iterated, and the PDG scale factor.

    The error facing the current mean is used for each measurement. If the iteration does not
    settle (possible when the mean crosses a value), the midpoint of the cycle is returned.
    """
    if not ms:
        raise ValueError("no measurements")
    x = np.array([m.value for m in ms])
    sym = np.array([0.5 * (m.up + m.dn) for m in ms])
    if np.any(sym <= 0):
        raise ValueError("every measurement needs a positive error")
    mean = prev = float(np.average(x, weights=sym**-2))
    for _ in range(max_iter):
        s = np.array([m.sigma_towards(mean) for m in ms])
        new = float(np.average(x, weights=s**-2))
        done = abs(new - mean) < 1e-10 * max(1.0, abs(mean))
        prev, mean = mean, new
        if done:
            break
    else:
        mean = 0.5 * (mean + prev)
    s = np.array([m.sigma_towards(mean) for m in ms])
    chi2 = float(np.sum(((x - mean) / s) ** 2))
    ndof = len(ms) - 1
    scale = max(1.0, float(np.sqrt(chi2 / ndof))) if ndof else 1.0
    return Average(mean, float(scale / np.sqrt(np.sum(s**-2))), chi2, ndof, scale)
