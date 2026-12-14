"""
test_blocks.py
The S^z-block Hamiltonian must reproduce the full (dense) Hamiltonian exactly.
"""
import os
import sys
from math import comb

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src", "heisenberg"))
from blocks import ground_energy, heisenberg_block, sz_sector_basis  # noqa: E402
from hamiltonian import heisenberg  # noqa: E402


def test_block_sizes_are_binomial():
    for N in [4, 6, 8, 10]:
        for n_up in range(N + 1):
            assert len(sz_sector_basis(N, n_up)) == comb(N, n_up)


def test_blocks_cover_full_hilbert_space():
    N = 8
    assert sum(len(sz_sector_basis(N, n)) for n in range(N + 1)) == 2 ** N


def test_block_is_symmetric():
    H = heisenberg_block(8, 4)
    assert abs(H - H.T).max() < 1e-12


def test_union_of_block_spectra_equals_full_spectrum():
    # Diagonalizing every block separately must give the same eigenvalues
    # as diagonalizing the full 2^N x 2^N matrix.
    N = 6
    full = np.linalg.eigvalsh(heisenberg(N))
    blocks = np.concatenate(
        [np.linalg.eigvalsh(heisenberg_block(N, n).toarray()) for n in range(N + 1)]
    )
    assert np.allclose(np.sort(blocks), full)


def test_open_chain_block_matches_dense():
    N = 6
    full = np.linalg.eigvalsh(heisenberg(N, periodic=False))
    blocks = np.concatenate(
        [np.linalg.eigvalsh(heisenberg_block(N, n, periodic=False).toarray())
         for n in range(N + 1)]
    )
    assert np.allclose(np.sort(blocks), full)


def test_lanczos_matches_dense_ground_state():
    N = 10
    E_dense = np.linalg.eigvalsh(heisenberg(N))[0]
    assert np.isclose(ground_energy(N), E_dense)
