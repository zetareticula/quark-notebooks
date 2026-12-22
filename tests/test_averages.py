import numpy as np
import pytest
from hypothesis import given
from hypothesis import strategies as st

from quarkmean.averages import Measurement, weighted_mean


def M(v, s, dn=None):
    return Measurement("m", v, s, s if dn is None else dn)


def test_textbook_symmetric_case():
    a = weighted_mean([M(10, 1), M(12, 2)])
    assert np.isclose(a.mean, 10.4)
    assert np.isclose(a.chi2, 0.8)
    assert a.scale == 1.0
    assert np.isclose(a.error, np.sqrt(0.8))


def test_scale_factor_inflates_discrepant_data():
    a = weighted_mean([M(0, 1), M(10, 1)])
    assert np.isclose(a.scale, np.sqrt(50))
    assert np.isclose(a.error, 5.0)


def test_asymmetric_errors_use_the_side_facing_the_mean():
    # Seen from above, the first value has error 5, not 1, so the mean sits near the second.
    a = weighted_mean([M(0, 5, 1), M(10, 1)])
    assert np.isclose(a.mean, 250 / 26)


@given(
    st.lists(
        st.tuples(st.floats(-1e4, 1e4), st.floats(0.1, 50), st.floats(0.1, 50)),
        min_size=1,
        max_size=8,
    )
)
def test_mean_lies_within_the_inputs(rows):
    a = weighted_mean([M(*r) for r in rows])
    v = [r[0] for r in rows]
    assert min(v) - 1e-6 <= a.mean <= max(v) + 1e-6
    assert a.error > 0


def test_rejects_bad_input():
    with pytest.raises(ValueError):
        weighted_mean([])
    with pytest.raises(ValueError):
        weighted_mean([M(1, 0)])
