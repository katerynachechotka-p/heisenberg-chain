"""
entropy.py
Half-chain entanglement entropy of the ground state.

Reshape the 2^N ground-state vector into a 2^(N/2) x 2^(N/2) matrix and take its SVD.
The singular values s_k are the Schmidt coefficients, and
    S = -sum_k s_k^2 ln(s_k^2).
For the critical Heisenberg chain, S grows logarithmically with N.

Planned: half_chain_entropy(psi, N)
"""
