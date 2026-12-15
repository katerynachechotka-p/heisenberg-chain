"""
entropy_scaling.py
Half-chain entanglement entropy of the Heisenberg ground state versus chain length N.

For a critical 1D chain with periodic boundaries, conformal field theory predicts
(Calabrese & Cardy, 2004)
    S(N) = (c / 3) ln(N / pi) + const,
where c is the central charge. The Heisenberg chain is described by a c = 1 theory,
so a fit of S against ln N should give a slope close to 1/3.

Run from the repository root:
    python scripts/entropy_scaling.py
Saves figures/entropy_scaling.png.
"""
import os
import sys

import matplotlib.pyplot as plt
import numpy as np

ROOT = os.path.join(os.path.dirname(__file__), "..")
sys.path.insert(0, os.path.join(ROOT, "src", "heisenberg"))
from entropy import half_chain_entropy  # noqa: E402
from hamiltonian import heisenberg  # noqa: E402

sizes = [4, 6, 8, 10, 12]
S = []
for N in sizes:
    w, v = np.linalg.eigh(heisenberg(N))
    S.append(half_chain_entropy(v[:, 0], N))
    print(f"N = {N:2d}   S_half = {S[-1]:.6f}")

# Fit S = (c/3) ln(N/pi) + b
x = np.log(np.array(sizes) / np.pi)
slope, b = np.polyfit(x, S, 1)
c = 3 * slope
print(f"fitted central charge c = {c:.3f}   (CFT prediction: 1)")

fig, ax = plt.subplots(figsize=(5.5, 4))
ax.plot(x, S, "o", label="exact diagonalization")
xs = np.linspace(x.min(), x.max(), 100)
ax.plot(xs, slope * xs + b, "-", label=f"fit: c = {c:.2f}")
ax.set_xlabel(r"$\ln(N/\pi)$")
ax.set_ylabel(r"half-chain entropy $S$")
ax.set_title("Entanglement grows logarithmically (c ≈ 1)")
ax.legend()
fig.tight_layout()

os.makedirs(os.path.join(ROOT, "figures"), exist_ok=True)
out = os.path.join(ROOT, "figures", "entropy_scaling.png")
fig.savefig(out, dpi=150)
print("saved", out)
