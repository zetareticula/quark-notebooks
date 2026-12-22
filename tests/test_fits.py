import numpy as np
import pytest
from scipy.integrate import quad

from quarkmean import fit_jpsi, fit_upsilon, load, opposite_sign
from quarkmean.fits import crystal_ball


@pytest.mark.parametrize("alpha,n", [(1.0, 3.0), (1.8, 3.0), (3.0, 5.0)])
def test_crystal_ball_has_unit_area(alpha, n):
    args = (0.0, 1.0, alpha, n)
    area = quad(crystal_ball, -np.inf, -alpha, args=args)[0]
    area += quad(crystal_ball, -alpha, np.inf, args=args)[0]
    assert np.isclose(area, 1, atol=1e-6)


def _pulls(fit, mass, key, n):
    """Refit Poisson pseudo-experiments drawn from the fitted model."""
    ref = fit(mass)
    centres = 0.5 * (ref.edges[1:] + ref.edges[:-1])
    rng = np.random.default_rng(20261221)
    out = []
    for _ in range(n):
        r = fit(np.repeat(centres, rng.poisson(ref.model)))
        if r.valid:
            out.append((r.values[key] - ref.values[key]) / r.errors[key])
    assert len(out) >= 0.95 * n
    return np.array(out)


@pytest.mark.parametrize(
    "name,fit,key", [("jpsi", fit_jpsi, "mean"), ("upsilon", fit_upsilon, "m1")]
)
def test_fit_errors_are_honest(name, fit, key):
    """If the quoted error is right, pulls have mean 0 and width 1."""
    pulls = _pulls(fit, opposite_sign(load(name)).M, key, 200)
    assert abs(pulls.mean()) < 0.25
    assert 0.85 < pulls.std() < 1.2


def test_same_sign_pairs_show_no_jpsi():
    df = load("jpsi")
    ss = df[df.Q1 * df.Q2 > 0].M
    peak = ss.between(3.04, 3.14).sum()
    side = 0.5 * (ss.between(2.90, 3.00).sum() + ss.between(3.20, 3.30).sum())
    assert abs(peak - side) < 5 * np.sqrt(peak + side / 2)
