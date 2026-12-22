"""From quarkonium to a string tension, and from there to a glueball mass.

Quarks in a J/psi or an Upsilon feel the potential  V(r) = -kappa / r + sigma r.  The linear part is
the flux tube, and sigma is the string tension. We solve the s-wave Schroedinger equation and choose
kappa and sigma so that the level spacings match the ones measured in CMS data.

This is a model, not a theorem: non-relativistic, no spin splitting, and with real light quarks
present, while the manuscript concerns gauge theory without quarks.
"""

import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import least_squares

from .averages import Measurement


def levels(mass, kappa, sigma, n=3, r_max=None, points=1500):
    """Lowest s-wave energies in GeV for two quarks of the given mass (GeV)."""
    r_max = r_max or 24.0 / (mass * sigma) ** (1 / 3)
    h = r_max / (points + 1)
    r = h * np.arange(1, points + 1)
    diag = 2 / (mass * h**2) - kappa / r + sigma * r
    off = np.full(points - 1, -1 / (mass * h**2))
    return eigh_tridiagonal(diag, off, select="i", select_range=(0, n - 1), eigvals_only=True)


def fit_string_tension(d2, d3, mb=4.8, start=(0.5, 0.18)):
    """kappa and sigma (GeV^2) from the 2S-1S and 3S-1S spacings of the Upsilon, in GeV."""

    def residual(p):
        e = levels(mb, *p)
        return [(e[1] - e[0] - d2) * 1000, (e[2] - e[0] - d3) * 1000]

    return least_squares(residual, start, bounds=([0.0, 0.02], [1.5, 0.6])).x


def joint_fit(spacings, mb=4.8, mc=1.5, start=(0.5, 0.18)):
    """Fit kappa and sigma to three spacings, each (value, error) in GeV:
    Upsilon 2S-1S, Upsilon 3S-1S and psi(2S)-J/psi. Returns kappa, sigma, covariance, chi2."""

    def model(p):
        b, c = levels(mb, *p), levels(mc, *p, n=2)
        return np.array([b[1] - b[0], b[2] - b[0], c[1] - c[0]])

    val, err = np.array(spacings).T
    fit = least_squares(lambda p: (model(p) - val) / err, start, bounds=([0.0, 0.02], [1.5, 0.6]))
    return fit.x[0], fit.x[1], np.linalg.inv(fit.jac.T @ fit.jac), float(2 * fit.cost)


# (m_b, m_c) in GeV. The first pair is the central choice; the others set the model error.
QUARK_MASSES = ((4.8, 1.5), (4.5, 1.3), (5.17, 1.84))

# m(0++) / sqrt(sigma) for SU(3) without quarks, and the lattice scale in MeV:
# Athenodorou and Teper, arXiv:2007.06422, as cited in the manuscript.
GLUEBALL_RATIO = (3.405, 0.021)
LATTICE_SQRT_SIGMA = (485.0, 6.0)

# Scalar mesons seen by WA102 at CERN in central production, the two usual glueball candidates.
# Table 7 of arXiv:hep-ex/0308010. MeV. The f0(1500) entries are three decay channels.
_W = "WA102 at CERN, table 7 of hep-ex/0308010"
CANDIDATES = {
    "f0(1500)": (
        Measurement("pi+ pi-", 1502, 10, 10, source=_W),
        Measurement("K+ K-", 1497, 10, 10, source=_W),
        Measurement("pi+ pi- pi+ pi-", 1510, 20, 20, source=_W),
    ),
    "f0(1710)": (Measurement("K+ K-", 1700, 15, 15, source=_W),),
}


def cern_bridge() -> dict:
    """The whole chain: CMS spacings -> string tension -> scalar glueball mass (MeV)."""
    from .data import load, opposite_sign
    from .fits import fit_jpsi, fit_psi2s, fit_upsilon

    ups = fit_upsilon(opposite_sign(load("upsilon")).M)
    charm = opposite_sign(load("jpsi")).M
    one, two = fit_jpsi(charm), fit_psi2s(charm)
    split_c = two.values["mean"] - one.values["mean"]
    err_c = float(np.hypot(two.errors["mean"], one.errors["mean"]))
    spacings = [
        (ups.values["d2"], ups.errors["d2"]),
        (ups.values["d3"], ups.errors["d3"]),
        (split_c, err_c),
    ]
    fits = [joint_fit(spacings, *m) for m in QUARK_MASSES]
    root = [1000 * f[1] ** 0.5 for f in fits]
    stat = 500 * fits[0][2][1, 1] ** 0.5 / fits[0][1] ** 0.5
    model = (max(root) - min(root)) / 2
    err = float(np.hypot(stat, model))
    # Bottom alone predicts charm: a test that uses no charm data.
    k, s = fit_string_tension(spacings[0][0], spacings[1][0])
    b = levels(1.5, k, s, n=2)
    ratio, dr = GLUEBALL_RATIO
    lat, dl = LATTICE_SQRT_SIGMA
    return {
        "spacings_MeV": [(1000 * v, 1000 * e) for v, e in spacings],
        "kappa": float(fits[0][0]),
        "sqrt_sigma_MeV": (root[0], float(stat), model),
        "chi2_ndof": (fits[0][3], 1),
        "charm_spacing_predicted_from_bottom_MeV": float(1000 * (b[1] - b[0])),
        "glueball_from_cern_MeV": (ratio * root[0], float(np.hypot(ratio * err, dr * root[0]))),
        "glueball_from_lattice_scale_MeV": (ratio * lat, float(np.hypot(ratio * dl, dr * lat))),
    }
