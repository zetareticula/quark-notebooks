import numpy as np
from hypothesis import given
from hypothesis import strategies as st

from quarkmean.kinematics import MUON_MASS, four_vector, invariant_mass, invariant_mass_ptetaphi

pt = st.floats(0.5, 200)
eta = st.floats(-2.4, 2.4)
phi = st.floats(-np.pi, np.pi)


def test_back_to_back_pair_at_rest():
    e = 1.5
    p = np.sqrt(e**2 - MUON_MASS**2)
    assert np.isclose(invariant_mass(e, p, 0, 0, e, -p, 0, 0), 2 * e)


@given(pt, eta, phi)
def test_single_particle_is_on_shell(a, b, c):
    e, px, py, pz = four_vector(a, b, c)
    assert np.isclose(e**2 - px**2 - py**2 - pz**2, MUON_MASS**2, atol=1e-8 * e**2)


@given(pt, eta, phi, pt, eta, phi)
def test_mass_at_least_two_muons(a1, b1, c1, a2, b2, c2):
    # The 1 MeV allowance covers cancellation for nearly collinear, fast muons.
    assert invariant_mass_ptetaphi(a1, b1, c1, a2, b2, c2) >= 2 * MUON_MASS - 1e-3


@given(pt, eta, phi, pt, eta, phi, st.floats(-3, 3), st.floats(-2, 2))
def test_invariant_under_rotation_and_boost(a1, b1, c1, a2, b2, c2, rot, boost):
    m = invariant_mass_ptetaphi(a1, b1, c1, a2, b2, c2)
    v1, v2 = four_vector(a1, b1, c1), four_vector(a2, b2, c2)

    def move(v):
        e, x, y, z = v
        x, y = x * np.cos(rot) - y * np.sin(rot), x * np.sin(rot) + y * np.cos(rot)
        return (
            e * np.cosh(boost) + z * np.sinh(boost),
            x,
            y,
            z * np.cosh(boost) + e * np.sinh(boost),
        )

    energy = move(v1)[0] + move(v2)[0]
    assert abs(invariant_mass(*move(v1), *move(v2)) ** 2 - m**2) < 1e-11 * energy**2 + 1e-9
