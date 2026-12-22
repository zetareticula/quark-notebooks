"""Extract quarkonium and Z masses from CMS open data, and average exotic-baryon measurements."""

from .averages import Average, Measurement, weighted_mean
from .data import DATASETS, load, opposite_sign
from .fits import FitResult, fit_jpsi, fit_psi2s, fit_upsilon, fit_z
from .kinematics import invariant_mass, invariant_mass_ptetaphi

__all__ = [
    "DATASETS",
    "Average",
    "FitResult",
    "Measurement",
    "fit_jpsi",
    "fit_psi2s",
    "fit_upsilon",
    "fit_z",
    "invariant_mass",
    "invariant_mass_ptetaphi",
    "load",
    "opposite_sign",
    "weighted_mean",
]
__version__ = "0.1.0"
