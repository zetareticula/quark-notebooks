"""``python -m quarkmean.report``: every number quoted in the book, as JSON."""

import json
import sys

import numpy as np

from .averages import weighted_mean
from .data import load, opposite_sign
from .exotics import PENTAQUARKS
from .fits import fit_jpsi, fit_upsilon, fit_z
from .kinematics import invariant_mass_ptetaphi

# PDG 2025 masses in MeV
PDG = {"jpsi": 3096.900, "upsilon1s": 9460.40, "d2": 563.0, "d3": 894.7, "z": 91188.0}


def z_masses():
    z = opposite_sign(load("z"))
    return invariant_mass_ptetaphi(z.pt1, z.eta1, z.phi1, z.pt2, z.eta2, z.phi2)


def _spread(values):
    return 0.5 * (max(values) - min(values))


def _entry(nominal, variants, key, pdg):
    v = 1000 * nominal.values[key]
    return {
        "value": round(v, 2),
        "stat": round(1000 * nominal.errors[key], 2),
        "model": round(1000 * _spread([r.values[key] for r in (nominal, *variants)]), 2),
        "pdg": pdg,
        "chi2_ndof": [round(nominal.chi2, 1), nominal.ndof],
    }


def compute() -> dict:
    """Fit everything. ``model`` is half the spread over alternative windows and shapes."""
    mj, my, mz = opposite_sign(load("jpsi")).M, opposite_sign(load("upsilon")).M, z_masses()
    j = fit_jpsi(mj)
    jv = [fit_jpsi(mj, tail=False), fit_jpsi(mj, 2.9, 3.3, 80), fit_jpsi(mj, bins=50)]
    y = fit_upsilon(my)
    yv = [fit_upsilon(my, bins=65), fit_upsilon(my, 8.8, 11.0, 110)]
    z = fit_z(mz)
    zv = [fit_z(mz, 78, 102, 48), fit_z(mz, 82, 100, 36), fit_z(mz, 84, 98, 28)]
    out = {
        "jpsi": _entry(j, jv, "mean", PDG["jpsi"]),
        "upsilon1s": _entry(y, yv, "m1", PDG["upsilon1s"]),
        "upsilon_2s_minus_1s": _entry(y, yv, "d2", PDG["d2"]),
        "upsilon_3s_minus_1s": _entry(y, yv, "d3", PDG["d3"]),
        "z_effective": _entry(z, zv, "mean", PDG["z"]),
    }
    # Use charm to set the momentum scale, then look at bottom.
    jj, yy = out["jpsi"], out["upsilon1s"]
    scale = PDG["jpsi"] / jj["value"]
    rel = [np.hypot(e["stat"], e["model"]) / e["value"] for e in (jj, yy)]
    out["upsilon1s_charm_calibrated"] = {
        "value": round(scale * yy["value"], 2),
        "error": round(float(scale * yy["value"] * np.hypot(*rel)), 2),
        "pdg": PDG["upsilon1s"],
        "scale": round(scale, 6),
    }
    penta = {}
    for p in PENTAQUARKS:
        a = weighted_mean(p.measurements)
        penta[p.name] = {
            "mean": round(a.mean, 2),
            "error": round(a.error, 2),
            "scale_factor": round(a.scale, 2),
            "threshold": round(p.threshold, 2),
            "below_threshold": round(p.threshold - a.mean, 2),
        }
    out["pentaquarks"] = penta
    return out


if __name__ == "__main__":
    json.dump(compute(), sys.stdout, indent=2)
    print()
