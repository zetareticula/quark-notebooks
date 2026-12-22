"""Load the CMS open-data samples shipped in ``data/`` and verify their checksums."""

import gzip
import hashlib
import io
import os
from dataclasses import dataclass
from pathlib import Path

import pandas as pd


@dataclass(frozen=True)
class Dataset:
    filename: str
    sha256: str  # of the uncompressed CSV, as mirrored by CMS open-data education
    events: int
    description: str


DATASETS = {
    "jpsi": Dataset(
        "Jpsimumu_Run2011A.csv.gz",
        "cdf903a7a80665a80b6c340389c9c2d9383d3d604fc7faad365202345f156e07",
        31892,
        "Dimuons, 2-5 GeV: J/psi and psi(2S), charm-anticharm states",
    ),
    "upsilon": Dataset(
        "Ymumu_Run2011A.csv.gz",
        "f0a35ed9e464abf1a3c447a9a0b5934bbd2625cfaae9ba0e31c0c7af05e36b55",
        37278,
        "Dimuons, 8-12 GeV: Upsilon(1S,2S,3S), bottom-antibottom states",
    ),
    "z": Dataset(
        "Zmumu_Run2011A.csv.gz",
        "034523c045a55633a91fb5df6b67638636c389e20e66a03b7361309058bf02a8",
        10583,
        "Dimuons, 60-120 GeV: the Z boson",
    ),
}


def data_dir() -> Path:
    """``$QUARKMEAN_DATA`` if set, else the first ``data/`` found going up from cwd or this file."""
    if env := os.environ.get("QUARKMEAN_DATA"):
        return Path(env)
    for start in (Path.cwd(), Path(__file__).resolve()):
        for p in (start, *start.parents):
            if (p / "data" / DATASETS["jpsi"].filename).exists():
                return p / "data"
    raise FileNotFoundError("data/ not found; set QUARKMEAN_DATA")


def load(name: str) -> pd.DataFrame:
    """Return one sample as a DataFrame. Raises ValueError if the file was altered."""
    ds = DATASETS[name]
    raw = gzip.decompress((data_dir() / ds.filename).read_bytes())
    digest = hashlib.sha256(raw).hexdigest()
    if digest != ds.sha256:
        raise ValueError(f"checksum mismatch for {ds.filename}: {digest}")
    return pd.read_csv(io.BytesIO(raw))


def opposite_sign(df: pd.DataFrame) -> pd.DataFrame:
    """Keep pairs of opposite charge. Same-sign pairs cannot come from a neutral resonance."""
    return df[df.Q1 * df.Q2 < 0]
