# heisenberg-chain

# Heisenberg Spin-½ Chain: Exact Diagonalization

Ground-state properties of the antiferromagnetic Heisenberg chain

$$
H = J \sum_{i} \mathbf{S}_i \cdot \mathbf{S}_{i+1}, \qquad J > 0,
$$

computed by exact diagonalization in Python.

## Physics background

**The model.** Each site carries a spin-½, and neighbouring spins interact through $J\,\mathbf{S}_i \cdot \mathbf{S}_{i+1}$. With $J > 0$ the coupling is antiferromagnetic: neighbours lower their energy by pointing in opposite directions.

**Why the answer is not obvious.** Two simple guesses for the ground state, compared with the exact result (energy per site, $J = 1$):

| State | Picture | $E_0/N$ |
|---|---|---|
| Néel (classical) | ↑↓↑↓↑↓ | $-0.25$ |
| Dimer (singlet pairs) | (↑↓−↓↑)(↑↓−↓↑)… | $-0.375$ |
| Exact (Bethe ansatz) | quantum superposition | $\tfrac14 - \ln 2 \approx -0.443$ |

The Néel state only gains energy from the $S^z S^z$ part of each bond. The dimer state gains a lot on half the bonds (a singlet has $\mathbf{S}_i\cdot\mathbf{S}_j = -\tfrac34$) but nothing on the others. The true ground state beats both by spreading singlet correlations across all bonds at once. That compromise is a genuinely many-body effect, and it is why we need numerics or the Bethe ansatz.

**Gapless chain.** For spin-½, the excitation gap vanishes as $N \to \infty$. Integer-spin chains behave differently: they have a finite energy gap (the Haldane gap), estimated at $\Delta \approx 0.41048\,J$ for $S = 1$ by quantum Monte Carlo (Todo & Kato, *Phys. Rev. Lett.* **87**, 047203, 2001). Extending this code to $S = 1$ is a planned next step.

**Why exact diagonalization runs out.** The Hilbert space has dimension $2^N$: about a million states at $N = 20$. Beyond a few dozen sites, methods that never store the full state are needed, such as quantum Monte Carlo and tensor networks (DMRG).


## Results so far

Ground-state energy per site, periodic chain, $J = 1$ (dense exact diagonalization):

| $N$ | $E_0/N$ |
|---|---|
| 4 | −0.500000 |
| 6 | −0.467129 |
| 8 | −0.456387 |
| 10 | −0.451545 |
| ∞ (Bethe ansatz) | $\tfrac14 - \ln 2 \approx -0.443147$ |

The finite chains approach the exact infinite-chain value from below as $N$ grows.

## Figures

**XXZ chain.** Ground-state energy per site against anisotropy Δ. Exact
diagonalization matches the ferromagnetic result Δ/4 for Δ < −1 and the
second-order Néel result −Δ/4 − 1/(4Δ) for large Δ.

![XXZ energy](figures/xxz_energy.png)

**Entanglement.** The half-chain entropy grows as (c/3) ln N, as conformal
field theory predicts. A fit over N = 4–12 gives c ≈ 0.95 (exact value: c = 1).

![Entropy scaling](figures/entropy_scaling.png)

## Status
In progress. This follows my [QHO solver](https://github.com/katerynachechotka-p/qho-solver), which uses the same pipeline: build $H$ as a matrix, diagonalize, benchmark against an exact result, check convergence.

## How to run

```bash
git clone https://github.com/katerynachechotka-p/heisenberg-chain.git
cd heisenberg-chain
pip install -r requirements.txt

python -m pytest tests            # 22 tests: two-spin, S^z blocks, Bethe limit, entropy, XXZ
python scripts/entropy_scaling.py # entanglement fit -> figures/entropy_scaling.png
python scripts/run_phase_diagram.py  # XXZ scan -> figures/xxz_energy.png (about 2 min)
```

## References

- H. Bethe, "Zur Theorie der Metalle," *Z. Phys.* **71**, 205 (1931): the Bethe ansatz
- L. Hulthén, *Arkiv för Matematik, Astronomi och Fysik* **26A** (1938): the exact ground-state energy $\tfrac14 - \ln 2$
- F. D. M. Haldane, *Phys. Rev. Lett.* **50**, 1153 (1983): integer-spin chains have a gap
- S. Todo and K. Kato, *Phys. Rev. Lett.* **87**, 047203 (2001): cluster algorithms for general-S spin chains
- A. W. Sandvik, "Computational Studies of Quantum Spin Systems," *AIP Conf. Proc.* **1297**, 135 (2010): lecture notes on exact diagonalization and quantum Monte Carlo
