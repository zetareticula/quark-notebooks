"""``pytest benchmarks --benchmark-only``"""

import numpy as np
import pytest

from quarkmean import DATASETS, fit_jpsi, fit_upsilon, fit_z, invariant_mass, load, opposite_sign
from quarkmean.cornell import cern_bridge
from quarkmean.lattice import Lattice
from quarkmean.report import z_masses

RNG = np.random.default_rng(0)


@pytest.mark.parametrize("n", [10_000, 1_000_000])
def test_invariant_mass(benchmark, n):
    args = [a for _ in range(2) for a in (RNG.uniform(50, 60, n), *RNG.normal(0, 10, (3, n)))]
    benchmark.extra_info["pairs"] = n
    benchmark(invariant_mass, *args)


def test_load_and_verify_jpsi(benchmark):
    assert len(benchmark(load, "jpsi")) == DATASETS["jpsi"].events


def test_fit_jpsi(benchmark):
    m = opposite_sign(load("jpsi")).M.to_numpy()
    assert benchmark(fit_jpsi, m).valid


def test_fit_upsilon(benchmark):
    m = opposite_sign(load("upsilon")).M.to_numpy()
    assert benchmark(fit_upsilon, m).valid


def test_fit_z(benchmark):
    m = np.asarray(z_masses())
    assert benchmark(fit_z, m).valid


def test_string_tension_chain(benchmark):
    assert benchmark(cern_bridge)["sqrt_sigma_MeV"][0] > 0


def test_numpy_lattice_sweep(benchmark):
    benchmark(Lattice(6, 2.3, 1).sweep)
