"""Checks on the CMS files themselves."""

import gzip

import numpy as np
import pytest

from quarkmean import DATASETS, invariant_mass, load
from quarkmean.data import data_dir

COLS = ("E", "px", "py", "pz")


@pytest.mark.parametrize("name", DATASETS)
def test_checksum_and_event_count(name):
    df = load(name)
    assert len(df) == DATASETS[name].events
    assert not df.isna().any().any()
    assert not df.duplicated(["Run", "Event"]).any()
    assert set(df.Q1) | set(df.Q2) == {-1, 1}


@pytest.mark.parametrize("name,window", [("jpsi", (2, 5)), ("upsilon", (8, 12))])
def test_our_mass_matches_the_mass_cms_published(name, window):
    df = load(name)
    m = invariant_mass(*(df[c + "1"] for c in COLS), *(df[c + "2"] for c in COLS))
    diff = np.abs(m - df.M)
    assert np.median(diff) < 5e-4  # GeV; the file keeps six significant digits
    assert np.percentile(diff, 99) < 5e-3
    assert df.M.between(*window).all()


@pytest.mark.parametrize("name,frac", [("jpsi", 0.03), ("upsilon", 0.04)])
def test_known_quirk_published_pt_disagrees_with_px_py(name, frac):
    """A few percent of global muons carry a pt from a different track fit than px, py."""
    df = load(name)
    bad = np.abs(df.pt1 / np.hypot(df.px1, df.py1) - 1) > 1e-3
    assert 0.01 < bad.mean() < frac


def test_altered_file_is_rejected(tmp_path, monkeypatch):
    ds = DATASETS["z"]
    raw = gzip.decompress((data_dir() / ds.filename).read_bytes())
    (tmp_path / ds.filename).write_bytes(gzip.compress(raw + b"\n"))
    monkeypatch.setenv("QUARKMEAN_DATA", str(tmp_path))
    with pytest.raises(ValueError, match="checksum"):
        load("z")
