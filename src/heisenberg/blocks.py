"""
blocks.py
Block-diagonalization of H by total S^z.

H conserves total S^z, so in a basis sorted by the number of up spins it splits
into N + 1 independent blocks of size C(N, n_up). The ground state lives in the
S^z = 0 block (n_up = N/2): for N = 16 that block has 12,870 states instead of 65,536.

Planned: sz_sector_basis(N, n_up), heisenberg_block(N, n_up)
"""
