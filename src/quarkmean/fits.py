"""Binned extended maximum-likelihood fits of the dimuon peaks."""

from dataclasses import dataclass, field

import numpy as np
from iminuit import Minuit
from scipy.special import erf, voigt_profile


@dataclass(frozen=True)
class FitResult:
    values: dict[str, float]
    errors: dict[str, float]
    chi2: float  # Baker-Cousins likelihood chi2
    ndof: int
    valid: bool
    edges: np.ndarray = field(repr=False)
    counts: np.ndarray = field(repr=False)
    model: np.ndarray = field(repr=False)
    background: np.ndarray = field(repr=False)


def crystal_ball(x, mean, sigma, alpha, n):
    """Gaussian core with a power-law tail below ``mean - alpha*sigma``; unit area."""
    t = (np.asarray(x) - mean) / sigma
    exp = np.exp(-0.5 * alpha * alpha)
    core = np.exp(-0.5 * np.maximum(t, -alpha) ** 2)
    tail = (n / alpha) ** n * exp * np.maximum(n / alpha - alpha - t, 1e-12) ** -n
    norm = sigma * (n / alpha / (n - 1) * exp + np.sqrt(np.pi / 2) * (1 + erf(alpha / np.sqrt(2))))
    return np.where(t > -alpha, core, tail) / norm


def gauss(x, mean, sigma):
    return np.exp(-0.5 * ((x - mean) / sigma) ** 2) / (sigma * np.sqrt(2 * np.pi))


def bernstein(u, c0, c1, c2):
    """Quadratic Bernstein polynomial on [0, 1]; nonnegative if the coefficients are."""
    return c0 * (1 - u) ** 2 + 2 * c1 * u * (1 - u) + c2 * u**2


def _run(edges, counts, model, background, start, limits, fixed=()):
    """Minimise the Baker-Cousins chi2. ``model`` returns expected counts per bin."""
    names = list(start)
    log_n = np.log(np.maximum(counts, 1))

    def cost(*p):
        mu = np.maximum(model(*p), 1e-9)
        return 2 * np.sum(mu - counts + counts * (log_n - np.log(mu)))

    m = Minuit(cost, *start.values(), name=names)
    m.errordef = Minuit.LEAST_SQUARES
    for k, lim in limits.items():
        m.limits[k] = lim
    for k in fixed:
        m.fixed[k] = True
    m.migrad(ncall=60000)
    if not m.valid:
        m.simplex().migrad(ncall=60000)
    m.hesse()
    p = tuple(m.values)
    return FitResult(
        dict(zip(names, m.values, strict=True)),
        dict(zip(names, m.errors, strict=True)),
        float(m.fval),
        int(len(counts) - m.nfit),
        bool(m.valid),
        edges,
        counts,
        model(*p),
        background(*p),
    )


def _hist(mass, lo, hi, bins):
    counts, edges = np.histogram(np.asarray(mass), bins=bins, range=(lo, hi))
    x = 0.5 * (edges[1:] + edges[:-1])
    return counts.astype(float), edges, x, edges[1] - edges[0], (x - lo) / (hi - lo)


def fit_jpsi(mass, lo=2.85, hi=3.35, bins=100, tail=True) -> FitResult:
    """J/psi: Crystal Ball plus a wider Gaussian with a common mean, on a smooth background."""
    counts, edges, x, w, u = _hist(mass, lo, hi, bins)
    n = counts.sum()

    def bkg(nsig, mean, s1, r, frac, alpha, c0, c1, c2):
        return bernstein(u, c0, c1, c2)

    def model(nsig, mean, s1, r, frac, alpha, c0, c1, c2):
        sig = frac * crystal_ball(x, mean, s1, alpha, 3.0) + (1 - frac) * gauss(x, mean, s1 * r)
        return nsig * w * sig + bernstein(u, c0, c1, c2)

    side = max(np.mean(np.r_[counts[:10], counts[-10:]]), 1.0)
    start = dict(nsig=0.7 * n, mean=3.095, s1=0.025, r=1.9, frac=0.6, alpha=1.7)
    start |= dict(c0=side, c1=side, c2=side)
    lim = dict(nsig=(0, 2 * n), mean=(3.05, 3.14), s1=(0.008, 0.08), r=(1.05, 4))
    lim |= dict(frac=(0.02, 0.98), alpha=(0.8, 5), c0=(0, None), c1=(0, None), c2=(0, None))
    fixed = ()
    if not tail:
        start["alpha"], fixed = 5.0, ("alpha",)
    return _run(edges, counts, model, bkg, start, lim, fixed)


def fit_psi2s(mass, lo=3.5, hi=3.9, bins=40) -> FitResult:
    """psi(2S), the next charm level up: one Gaussian on a smooth background."""
    counts, edges, x, w, u = _hist(mass, lo, hi, bins)
    n = counts.sum()

    def bkg(nsig, mean, sigma, c0, c1, c2):
        return bernstein(u, c0, c1, c2)

    def model(nsig, mean, sigma, c0, c1, c2):
        return nsig * w * gauss(x, mean, sigma) + bernstein(u, c0, c1, c2)

    side = max(np.mean(np.r_[counts[:6], counts[-6:]]), 1.0)
    start = dict(nsig=0.3 * n, mean=3.683, sigma=0.032, c0=side, c1=side, c2=side)
    lim = dict(nsig=(0, n), mean=(3.63, 3.74), sigma=(0.01, 0.08))
    lim |= dict(c0=(0, None), c1=(0, None), c2=(0, None))
    return _run(edges, counts, model, bkg, start, lim)


def fit_upsilon(mass, lo=8.6, hi=11.2, bins=130) -> FitResult:
    """Three Upsilon states: 1S mass, 2S-1S and 3S-1S splittings, width scaling with mass."""
    counts, edges, x, w, u = _hist(mass, lo, hi, bins)
    n = counts.sum()

    def bkg(n1, n2, n3, m1, d2, d3, s, alpha, c0, c1, c2):
        return bernstein(u, c0, c1, c2)

    def model(n1, n2, n3, m1, d2, d3, s, alpha, c0, c1, c2):
        out = bernstein(u, c0, c1, c2)
        for ni, mi in ((n1, m1), (n2, m1 + d2), (n3, m1 + d3)):
            out = out + ni * w * crystal_ball(x, mi, s * mi / m1, alpha, 3.0)
        return out

    side = max(np.mean(np.r_[counts[:5], counts[-5:]]), 1.0)
    start = dict(n1=0.2 * n, n2=0.06 * n, n3=0.04 * n, m1=9.46, d2=0.56, d3=0.89, s=0.09)
    start |= dict(alpha=1.6, c0=side, c1=side, c2=side)
    lim = dict(n1=(0, n), n2=(0, n), n3=(0, n), m1=(9.3, 9.6), d2=(0.4, 0.7), d3=(0.75, 1.05))
    lim |= dict(s=(0.03, 0.2), alpha=(0.8, 5), c0=(0, None), c1=(0, None), c2=(0, None))
    return _run(edges, counts, model, bkg, start, lim)


Z_WIDTH = 2.4955  # GeV, PDG 2025. The resolution is fitted; the natural width is not.


def fit_z(mass, lo=80.0, hi=100.0, bins=40) -> FitResult:
    """Z boson: Breit-Wigner of fixed natural width smeared by a Gaussian, on an exponential.

    The exponential also absorbs photon exchange and final-state radiation, so the fitted mean
    is an effective peak position, not a Z-mass measurement in the LEP convention.
    """
    counts, edges, x, w, u = _hist(mass, lo, hi, bins)
    n = counts.sum()

    def bkg(nsig, mean, sigma, c, k):
        return c * np.exp(-k * u)

    def model(nsig, mean, sigma, c, k):
        return nsig * w * voigt_profile(x - mean, sigma, Z_WIDTH / 2) + c * np.exp(-k * u)

    start = dict(nsig=0.9 * n, mean=91.0, sigma=1.5, c=max(counts[:4].mean(), 1.0), k=1.0)
    lim = dict(nsig=(0, 2 * n), mean=(88, 94), sigma=(0.1, 5), c=(0, None), k=(-5, 20))
    return _run(edges, counts, model, bkg, start, lim)
