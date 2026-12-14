"""
test_bethe.py
Finite chains approach the Bethe-ansatz energy per site, E0/N -> 1/4 - ln 2.

For the periodic chain, conformal field theory (central charge c = 1, spin-wave
velocity v = pi/2) gives the leading finite-size correction
    E0/N - e_inf = -pi c v / (6 N^2) = -pi^2 / (12 N^2),
so E0/N approaches the limit from below.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src", "heisenberg"))
from blocks import ground_energy  # noqa: E402

BETHE = 0.25 - np.log(2)          # -0.443147...


def test_approaches_bethe_limit():
    errors = [abs(ground_energy(N) / N - BETHE) for N in [8, 12, 16]]
    assert errors[0] > errors[1] > errors[2]
    assert errors[2] < 5e-3


def test_energy_is_below_bethe_limit():
    # Even-N periodic chains sit below the infinite-chain value.
    for N in [8, 12, 16]:
        assert ground_energy(N) / N < BETHE


def test_finite_size_scaling():
    # E0/N - e_inf ~ -pi^2 / (12 N^2) to leading order: check within 5 %
    # (log corrections make it slightly larger in magnitude).
    N = 16
    predicted = -np.pi ** 2 / (12 * N ** 2)
    actual = ground_energy(N) / N - BETHE
    assert abs(actual - predicted) / abs(predicted) < 0.05


def test_known_values():
    assert np.isclose(ground_energy(8) / 8, -0.456387, atol=1e-6)
    assert np.isclose(ground_energy(12) / 12, -0.448949, atol=1e-6)
