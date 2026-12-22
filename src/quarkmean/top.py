"""The top quark: averages of published masses, its lifetime and its decays. Masses in GeV.

No open top-quark sample ships with this repository, so this module combines published results.
"""

import numpy as np

from .averages import Measurement

HBAR = 6.582119569e-25  # GeV s
FERMI = 1.1663788e-5  # GeV^-2
W_MASS, ALPHA_S = 80.377, 0.1076  # GeV; alpha_s at the top mass


def _m(label, value, stat, up, down=None):
    return Measurement(label, value, stat, stat, up, up if down is None else down)


# First observation, 1995. C. Quigg, "A Tevatron Testament" (quoted total errors).
DISCOVERY = (_m("CDF 1995", 176, 0, 13), _m("D0 1995", 199, 0, 30))

# Inputs above the "do not use" line of the PDG listings for direct measurements.
PDG_2020 = (
    _m("ATLAS, 7 and 8 TeV", 172.69, 0.25, 0.41),
    _m("CMS, leptons and jets", 172.26, 0.07, 0.61),
    _m("CMS, two leptons", 172.33, 0.14, 0.66, 0.72),
    _m("CMS, single top 2017", 172.95, 0.77, 0.97, 0.93),
    _m("CMS, 7 and 8 TeV", 172.44, 0.13, 0.47),
    _m("Tevatron, CDF and D0", 174.30, 0.35, 0.54),
)
PDG_2026 = (
    _m("ATLAS, boosted top", 172.95, 0, 0.53),
    _m("ATLAS and CMS, 7 and 8 TeV", 172.52, 0.14, 0.30),
    _m("ATLAS, lepton pairs", 174.41, 0.39, 0.71),
    _m("CMS, lepton and jets", 171.77, 0, 0.37),
    _m("CMS, boosted top", 173.06, 0.24, 0.80),
    _m("CMS, single top", 172.13, 0, 0.76, 0.77),
    _m("CMS, boosted jet mass", 172.6, 0, 2.5),
    _m("CMS, all jets", 172.34, 0.20, 0.70),
    _m("CMS, two leptons", 172.33, 0.14, 0.66, 0.72),
    _m("Tevatron, CDF and D0", 174.30, 0.35, 0.54),
)
QUOTED = {2020: (172.76, 0.30, 1.2), 2026: (172.60, 0.27, 1.5)}  # PDG mean, error, scale

# CKM magnitudes, global fit, PDG 2026 review.
CKM = {"bottom": 0.999115, "strange": 0.04117, "down": 0.00863}


def width(mass: float) -> float:
    """Decay width in GeV: lowest order plus the first QCD correction, as in the PDG review."""
    r = (W_MASS / mass) ** 2
    qcd = 1 - 2 * ALPHA_S / (3 * np.pi) * (2 * np.pi**2 / 3 - 2.5)
    return FERMI * mass**3 / (8 * np.pi * 2**0.5) * (1 - r) ** 2 * (1 + 2 * r) * qcd


def lifetime(mass: float) -> float:
    """Mean lifetime in seconds."""
    return HBAR / width(mass)


def string_time(root_sigma: float) -> float:
    """Rough time in seconds for a flux tube of tension root_sigma (GeV) to form: hbar / E."""
    return HBAR / root_sigma


def decay_shares() -> dict[str, float]:
    total = sum(v**2 for v in CKM.values())
    return {k: v**2 / total for k, v in CKM.items()}
