"""
entropy.py
Half-chain entanglement entropy of the ground state.

Reshape the 2^N ground-state vector into a 2^(N/2) x 2^(N/2) matrix and take its SVD.
The singular values s_k are the Schmidt coefficients, and
    S = -sum_k s_k^2 ln(s_k^2).
For the critical Heisenberg chain, S grows logarithmically with N.

Planned: half_chain_entropy(psi, N)
"""
import numpy as np


def half_chain_entropy(psi, N, cut=None):
    """Von Neumann entropy between sites [0, cut) and [cut, N) of a normalized state."""
    cut = N // 2 if cut is None else cut
    M = np.asarray(psi).reshape(2**cut, 2**(N - cut))   # rows: left block, columns: right block
    s = np.linalg.svd(M, compute_uv=False)              # Schmidt coefficients
    p = s**2
    p = p[p > 1e-15]                                    # drop numerical zeros (0 ln 0 = 0)
    return float(-np.sum(p * np.log(p)))


if __name__ == "__main__":
    try:
        from .hamiltonian import heisenberg
    except ImportError:
        from hamiltonian import heisenberg

    singlet = np.array([0, 1, -1, 0]) / np.sqrt(2)      # (|ud> - |du>)/sqrt(2)
    print(f"singlet: S = {half_chain_entropy(singlet, 2):.6f}   (ln 2 = {np.log(2):.6f})")
    for N in [4, 6, 8, 10]:
        w, v = np.linalg.eigh(heisenberg(N))
        print(f"N = {N:2d}   S_half = {half_chain_entropy(v[:, 0], N):.6f}")
