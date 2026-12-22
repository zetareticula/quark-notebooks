import numpy as np
from scipy.special import ai_zeros

from quarkmean.cornell import cern_bridge, fit_string_tension, levels


def test_pure_string_gives_airy_levels():
    exact = -ai_zeros(3)[0] * (0.18**2 / 4.8) ** (1 / 3)
    assert np.allclose(levels(4.8, 0, 0.18), exact, rtol=1e-4)


def test_pure_coulomb_gives_hydrogen():
    assert np.isclose(levels(4.8, 0.5, 1e-9, n=1, r_max=40)[0], -4.8 * 0.5**2 / 4, rtol=1e-3)


def test_fit_recovers_what_went_in():
    e = levels(4.8, 0.45, 0.19)
    assert np.allclose(fit_string_tension(e[1] - e[0], e[2] - e[0]), (0.45, 0.19), rtol=1e-3)


def test_chain_from_cms_data():
    b = cern_bridge()
    root, stat, model = b["sqrt_sigma_MeV"]
    assert 380 < root < 470  # potential models in the literature give roughly 400 to 440
    predicted, measured = b["charm_spacing_predicted_from_bottom_MeV"], b["spacings_MeV"][2][0]
    assert abs(predicted / measured - 1) < 0.08
    assert np.isclose(b["glueball_from_cern_MeV"][0], 3.405 * root)
