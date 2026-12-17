
Test entropy xxz
 · PY
"""
test_entropy_xxz.py
Checks on entanglement entropy and on the XXZ Hamiltonian.
"""
import os
import sys
 
import numpy as np
 
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src", "heisenberg"))
from entropy import half_chain_entropy  # noqa: E402
from hamiltonian import heisenberg  # noqa: E402
from xxz import xxz  # noqa: E402
 
 
# ---------- entanglement entropy ----------
 
def test_product_state_has_zero_entropy():
    # |up up up up> is a product state: no entanglement between halves.
    psi = np.zeros(2 ** 4)
    psi[0] = 1.0
    assert np.isclose(half_chain_entropy(psi, 4), 0.0)
 
 
def test_singlet_has_entropy_ln2():
    # A maximally entangled pair of qubits carries exactly ln 2.
    singlet = np.array([0, 1, -1, 0]) / np.sqrt(2)
    assert np.isclose(half_chain_entropy(singlet, 2), np.log(2))
 
 
def test_entropy_bounded_by_cut_size():
    # S <= (number of sites on the smaller side) * ln 2.
    N = 8
    w, v = np.linalg.eigh(heisenberg(N))
    S = half_chain_entropy(v[:, 0], N)
    assert 0 < S <= (N // 2) * np.log(2)
 
 
def test_entropy_symmetric_under_swapping_halves():
    # Cutting after site k or after site N - k gives the same entropy for a
    # translation-invariant ring (same Schmidt values).
    N = 8
    w, v = np.linalg.eigh(heisenberg(N))
    psi = v[:, 0]
    assert np.isclose(half_chain_entropy(psi, N, cut=3), half_chain_entropy(psi, N, cut=5))
