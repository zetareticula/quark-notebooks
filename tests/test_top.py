import json
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

from quarkmean import weighted_mean
from quarkmean.top import PDG_2020, PDG_2026, QUOTED, decay_shares, lifetime, string_time, width


@pytest.mark.parametrize("year,inputs", [(2020, PDG_2020), (2026, PDG_2026)])
def test_reproduces_the_pdg_average(year, inputs):
    a, (mean, err, scale) = weighted_mean(inputs), QUOTED[year]
    assert round(a.mean, 2) == mean
    assert abs(a.error - err) < 0.02
    assert abs(a.scale - scale) < 0.08


def test_width_and_lifetime():
    assert np.isclose(width(172.5), 1.326, rtol=0.02)  # PDG review, with higher orders
    assert np.isclose(width(175) / width(170), 1.394 / 1.258, rtol=0.005)
    assert 4.7e-25 < lifetime(172.76) < 5.1e-25


def test_decays_before_the_string_forms():
    assert string_time(0.421) > 2.5 * lifetime(172.76)


def test_decay_shares():
    s = decay_shares()
    assert np.isclose(sum(s.values()), 1)
    assert np.allclose([s["bottom"], s["strange"], s["down"]], [0.998, 0.0017, 0.00007], rtol=0.07)


@pytest.mark.skipif(not shutil.which("node"), reason="needs Node.js")
@pytest.mark.parametrize("inputs", [PDG_2020, PDG_2026, PDG_2026[:1], PDG_2026[2:5]])
def test_dashboard_average_matches(inputs):
    rows = json.dumps([[m.value, m.up, m.dn] for m in inputs])
    code = (
        "const {weightedMean}=require('./dashboard/average.js');"
        f"console.log(JSON.stringify(weightedMean({rows})))"
    )
    root = Path(__file__).resolve().parents[1]
    r = json.loads(subprocess.check_output(["node", "-e", code], cwd=root))
    a = weighted_mean(inputs)
    assert np.allclose([r["mean"], r["err"], r["scale"]], [a.mean, a.error, a.scale])
