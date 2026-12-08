"""
heisenberg.py
Exact diagonalization of the spin-1/2 antiferromagnetic Heisenberg chain.
H = J * sum_i S_i . S_{i+1}, periodic boundaries, J = 1.
"""
import numpy as np

# Spin-1/2 operators (S = sigma / 2)
sx = np.array([[0, 1], [1, 0]]) / 2
sy = np.array([[0, -1j], [1j, 0]]) / 2
sz = np.array([[1, 0], [0, -1]]) / 2


def site_op(op, i, N):
    """Place a single-site operator `op` at site i of an N-site chain."""
    out = np.array([[1.0]])
    for k in range(N):
        out = np.kron(out, op if k == i else np.eye(2))
    return out


def heisenberg(N, J=1.0, periodic=True):
    """Dense Heisenberg Hamiltonian for N spins (2^N x 2^N matrix)."""
    H = np.zeros((2**N, 2**N), dtype=complex)
    bonds = N if periodic else N - 1
    for i in range(bonds):
        j = (i + 1) % N
        for s in (sx, sy, sz):
            H += J * site_op(s, i, N) @ site_op(s, j, N)
    return H.real


if __name__ == "__main__":
    for N in [4, 6, 8, 10]:
        E0 = np.linalg.eigvalsh(heisenberg(N))[0]
        print(f"N = {N:2d}   E0/N = {E0 / N:.6f}")
    print("Bethe ansatz limit: 1/4 - ln 2 =", round(0.25 - np.log(2), 6))


"""
N =  4   E0/N = -0.500000
N =  6   E0/N = -0.467129
N =  8   E0/N = -0.456387
N = 10   E0/N = -0.451545
Bethe ansatz limit: 1/4 - ln 2 = -0.443147

"""
