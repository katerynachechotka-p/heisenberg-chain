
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



# ---------- XXZ chain ----------

def test_xxz_at_delta_one_is_heisenberg():
    N = 6
    assert np.allclose(xxz(N, 1.0), heisenberg(N))


def test_xy_model_matches_free_fermions():
    # At Delta = 0, Sx Sx + Sy Sy = (S+_i S-_j + S-_i S+_j) / 2 is a hopping term.
    # The Jordan-Wigner transformation turns the chain into free fermions with
    # single-particle energies eps_k = cos k (sign of J/2 hopping absorbed by k -> k + pi).
    # The ground state fills the N/2 lowest levels. For N = 10 the number of fermions
    # N/2 = 5 is odd, so the fermions see periodic boundary conditions: k = 2 pi m / N.
    N = 10
    k = 2 * np.pi * np.arange(N) / N
    eps = np.cos(k)                             # single-particle energies (J = 1)
    E_free = np.sort(eps)[: N // 2].sum()       # fill the N/2 lowest levels (half filling)
    E_ed = np.linalg.eigvalsh(xxz(N, 0.0))[0]
    assert np.isclose(E_ed, E_free)


def test_ferromagnetic_energy_is_exact():
    # For Delta < -1 the fully polarized state is the ground state, E0 = N * Delta / 4.
    N, Delta = 6, -1.5
    assert np.isclose(np.linalg.eigvalsh(xxz(N, Delta))[0], N * Delta / 4)

