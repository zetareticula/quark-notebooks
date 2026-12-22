"""Physics results. Tolerances are stated in units of the quoted errors, not tuned per value."""

import numpy as np
import pytest

from quarkmean.report import compute


@pytest.fixture(scope="module")
def r():
    return compute()


def nsigma(e, err):
    return abs(e["value"] - e["pdg"]) / err


def test_fits_describe_the_data(r):
    for k in ("jpsi", "upsilon1s", "z_effective"):
        chi2, ndof = r[k]["chi2_ndof"]
        assert chi2 / ndof < 1.6, k


def test_raw_momentum_scale_is_low_by_about_a_permille(r):
    """Uncalibrated tracks: both quark systems come out low by the same fraction."""
    jpsi = r["jpsi"]["value"] / r["jpsi"]["pdg"] - 1
    ups = r["upsilon1s"]["value"] / r["upsilon1s"]["pdg"] - 1
    assert -2e-3 < jpsi < -5e-4
    assert abs(jpsi - ups) < 3 * np.hypot(r["upsilon1s"]["stat"], r["upsilon1s"]["model"]) / 9460


def test_charm_calibration_predicts_the_bottom_mass(r):
    e = r["upsilon1s_charm_calibrated"]
    assert nsigma(e, e["error"]) < 3


@pytest.mark.parametrize("key", ["upsilon_2s_minus_1s", "upsilon_3s_minus_1s"])
def test_upsilon_splittings(r, key):
    e = r[key]
    assert nsigma(e, np.hypot(e["stat"], e["model"])) < 3


def test_z_peak_position(r):
    """Effective peak: photon radiation and the raw scale pull it low. Not a Z-mass measurement."""
    assert 90_500 < r["z_effective"]["value"] < 91_200


def test_pentaquarks_sit_near_hadron_pair_thresholds(r):
    for name, p in r["pentaquarks"].items():
        assert abs(p["below_threshold"]) < 25, name
    # Two experiments, one state: they differ enough that the PDG recipe inflates the error.
    assert r["pentaquarks"]["Pcs(4459)0"]["scale_factor"] > 1
