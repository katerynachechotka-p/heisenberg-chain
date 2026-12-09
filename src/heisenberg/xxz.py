"""
xxz.py
XXZ chain: H = J sum_i (Sx_i Sx_{i+1} + Sy_i Sy_{i+1} + Delta Sz_i Sz_{i+1}).

Delta = 1 recovers the isotropic Heisenberg chain (hamiltonian.py).
Delta = 0 is the XY model.
For J > 0: Delta > 1 is a gapped antiferromagnetic (Neel) phase,
-1 < Delta <= 1 is a gapless critical phase, and Delta < -1 is ferromagnetic.

Planned: xxz(N, Delta, J=1.0, periodic=True), and a scan of E0/N versus Delta
"""
