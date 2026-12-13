"""
xxz.py
XXZ chain: H = J sum_i (Sx_i Sx_{i+1} + Sy_i Sy_{i+1} + Delta Sz_i Sz_{i+1}).

Delta = 1 recovers the isotropic Heisenberg chain (hamiltonian.py).
Delta = 0 is the XY model.
For J > 0: Delta > 1 is a gapped antiferromagnetic (Neel) phase,
-1 < Delta <= 1 is a gapless critical phase, and Delta < -1 is ferromagnetic.

Planned: xxz(N, Delta, J=1.0, periodic=True), and a scan of E0/N versus Delta
"""


import numpy as np

try:
    from .hamiltonian import site_op, sx, sy, sz
except ImportError:
    from hamiltonian import site_op, sx, sy, sz


def xxz(N, Delta, J=1.0, periodic=True):
    """Dense XXZ Hamiltonian for N spin-1/2 sites (2^N x 2^N matrix)."""
    H = np.zeros((2**N, 2**N), dtype=complex)
    bonds = N if periodic else N - 1
    for i in range(bonds):
        j = (i + 1) % N
        H += J * (site_op(sx, i, N) @ site_op(sx, j, N)
                  + site_op(sy, i, N) @ site_op(sy, j, N)
                  + Delta * site_op(sz, i, N) @ site_op(sz, j, N))
    return H.real


if __name__ == "__main__":
    N = 8
    print(f"Ground-state energy per site, N = {N}, periodic:")
    for Delta in [-0.5, 0.0, 0.5, 1.0, 1.5, 2.0]:
        E0 = np.linalg.eigvalsh(xxz(N, Delta))[0]
        print(f"  Delta = {Delta:4.1f}   E0/N = {E0 / N:.6f}")
