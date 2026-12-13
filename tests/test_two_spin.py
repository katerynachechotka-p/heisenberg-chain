"""
test_two_spin.py
Sanity checks on the smallest systems, where the answer is known by hand.

Two spin-1/2 coupled by J S1.S2 have total spin 0 (singlet) or 1 (triplet):
    S1.S2 = [S(S+1) - 3/4 - 3/4] / 2  ->  -3/4 (singlet, x1), +1/4 (triplet, x3)
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src", "heisenberg"))
from hamiltonian import heisenberg, site_op, sz  # noqa: E402


def test_two_spin_spectrum():
    # Open chain with N = 2 has exactly one bond.
    H = heisenberg(2, periodic=False)
    E = np.linalg.eigvalsh(H)
    assert np.allclose(E, [-0.75, 0.25, 0.25, 0.25])


def test_singlet_is_ground_state():
    H = heisenberg(2, periodic=False)
    singlet = np.array([0, 1, -1, 0]) / np.sqrt(2)      # (|ud> - |du>) / sqrt 2
    assert np.allclose(H @ singlet, -0.75 * singlet)


def test_hamiltonian_is_hermitian():
    H = heisenberg(6)
    assert np.allclose(H, H.conj().T)


def test_total_sz_is_conserved():
    # [H, S^z_total] = 0 is what makes the block decomposition in blocks.py possible.
    N = 6
    H = heisenberg(N)
    Sz_tot = sum(site_op(sz, i, N) for i in range(N))
    assert np.allclose(H @ Sz_tot, Sz_tot @ H)


def test_four_site_ring():
    # Periodic N = 4 ring: exact ground energy is -2 J.
    E0 = np.linalg.eigvalsh(heisenberg(4))[0]
    assert np.isclose(E0, -2.0)
