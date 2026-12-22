"""Relativistic kinematics for muon pairs. Units: GeV, c = 1."""

import numpy as np

MUON_MASS = 0.1056583755  # GeV


def invariant_mass(e1, px1, py1, pz1, e2, px2, py2, pz2):
    """Mass of a pair from two four-vectors.

    Rounding in the input can push m^2 slightly below zero; those are clipped to 0.
    """
    e, px = np.add(e1, e2), np.add(px1, px2)
    py, pz = np.add(py1, py2), np.add(pz1, pz2)
    return np.sqrt(np.maximum(e * e - px * px - py * py - pz * pz, 0.0))


def four_vector(pt, eta, phi, mass=MUON_MASS):
    """(E, px, py, pz) from detector coordinates."""
    pt = np.asarray(pt, dtype=float)
    px, py, pz = pt * np.cos(phi), pt * np.sin(phi), pt * np.sinh(eta)
    return np.sqrt(px * px + py * py + pz * pz + mass * mass), px, py, pz


def invariant_mass_ptetaphi(pt1, eta1, phi1, pt2, eta2, phi2, mass=MUON_MASS):
    """Mass of a pair from (pt, eta, phi), keeping the lepton mass."""
    return invariant_mass(*four_vector(pt1, eta1, phi1, mass), *four_vector(pt2, eta2, phi2, mass))
