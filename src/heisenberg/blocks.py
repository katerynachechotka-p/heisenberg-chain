"""
blocks.py
Block-diagonalization of H by total S^z.

H conserves total S^z, so in a basis sorted by the number of up spins it splits
into N + 1 independent blocks of size C(N, n_up). The ground state lives in the
S^z = 0 block (n_up = N/2): for N = 16 that block has 12,870 states instead of 65,536.

Planned: sz_sector_basis(N, n_up), heisenberg_block(N, n_up)
"""

from itertools import combinations

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh


def sz_sector_basis(N, n_up):
    """All basis states (as integers) with exactly n_up up spins, sorted."""
    return sorted(sum(1 << k for k in c) for c in combinations(range(N), n_up))


def heisenberg_block(N, n_up, J=1.0, periodic=True):
    """Sparse Heisenberg Hamiltonian restricted to the sector with n_up up spins.

    S_i . S_j = Sz_i Sz_j + (S+_i S-_j + S-_i S+_j)/2:
      - diagonal: +J/4 if the two spins are parallel, -J/4 if antiparallel
      - off-diagonal: J/2 between states that differ by swapping an antiparallel pair
    """
    basis = sz_sector_basis(N, n_up)
    index = {s: k for k, s in enumerate(basis)}
    rows, cols, vals = [], [], []
    bonds = N if periodic else N - 1
    for k, s in enumerate(basis):
        diag = 0.0
        for i in range(bonds):
            j = (i + 1) % N
            if ((s >> i) & 1) == ((s >> j) & 1):
                diag += 0.25 * J
            else:
                diag -= 0.25 * J
                flipped = s ^ ((1 << i) | (1 << j))      # swap the antiparallel pair
                rows.append(index[flipped]); cols.append(k); vals.append(0.5 * J)
        rows.append(k); cols.append(k); vals.append(diag)
    D = len(basis)
    return coo_matrix((vals, (rows, cols)), shape=(D, D)).tocsr()


def ground_energy(N, J=1.0, periodic=True):
    """Ground-state energy from the S^z = 0 block using sparse Lanczos (eigsh)."""
    H = heisenberg_block(N, N // 2, J, periodic)
    return eigsh(H, k=1, which='SA')[0][0]


if __name__ == "__main__":
    for N in [8, 12, 16, 20]:
        D = len(sz_sector_basis(N, N // 2))
        print(f"N = {N:2d}   block size {D:7d} (full 2^N = {2**N:8d})   "
              f"E0/N = {ground_energy(N) / N:.6f}")
    print("Bethe ansatz limit: 1/4 - ln 2 =", round(0.25 - np.log(2), 6))
