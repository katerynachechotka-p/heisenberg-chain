"""
Ground-state energy per site of the XXZ chain as a function of the anisotropy Delta.

    H = J sum_i (Sx_i Sx_{i+1} + Sy_i Sy_{i+1} + Delta Sz_i Sz_{i+1}),   J = 1, periodic

Three regimes (for J > 0):
    Delta < -1      ferromagnetic: all spins aligned, E0/N = Delta / 4 exactly
    -1 < Delta <= 1 gapless critical phase (Delta = 0 is the XY model, Delta = 1 Heisenberg)
    Delta > 1       gapped Neel antiferromagnet. For large Delta, second-order perturbation
                    theory around the Neel state gives E0/N = -Delta/4 - 1/(4 Delta):
                    each bond can virtually swap its antiparallel pair (matrix element J/2)
                    at an energy cost Delta (two neighbouring bonds become parallel).

Run from the repository root:
    python scripts/run_phase_diagram.py
Saves figures/xxz_energy.png.
"""
import os
import sys

import matplotlib.pyplot as plt
import numpy as np

ROOT = os.path.join(os.path.dirname(__file__), "..")
sys.path.insert(0, os.path.join(ROOT, "src", "heisenberg"))
from xxz import xxz  # noqa: E402

deltas = np.linspace(-2.0, 3.0, 26)
sizes = [6, 8, 10]

fig, ax = plt.subplots(figsize=(6, 4))
for N in sizes:
    E = [np.linalg.eigvalsh(xxz(N, d))[0] / N for d in deltas]
    ax.plot(deltas, E, marker="o", ms=3, label=f"N = {N}")

# Limits that can be checked by hand
ax.plot(deltas[deltas < -1], deltas[deltas < -1] / 4, "k--", lw=1, label=r"ferromagnet $\Delta/4$")
big = deltas[deltas >= 1.4]
ax.plot(big, -big / 4 - 1 / (4 * big), "k:", lw=1.5, label=r"Néel + 2nd order: $-\Delta/4 - 1/(4\Delta)$")
ax.axvline(-1, color="grey", lw=0.8)
ax.axvline(1, color="grey", lw=0.8)

ax.set_xlabel(r"anisotropy $\Delta$")
ax.set_ylabel(r"$E_0 / N$")
ax.set_title("XXZ chain: ground-state energy per site")
ax.legend(fontsize=8)
fig.tight_layout()

os.makedirs(os.path.join(ROOT, "figures"), exist_ok=True)
out = os.path.join(ROOT, "figures", "xxz_energy.png")
fig.savefig(out, dpi=150)
print("saved", out)

# Print a few values for the README
for d in [-1.5, 0.0, 1.0, 2.0]:
    print(f"Delta = {d:5.1f}   E0/N (N=10) = {np.linalg.eigvalsh(xxz(10, d))[0] / 10:.6f}")
