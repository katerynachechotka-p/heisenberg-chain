# heisenberg-chain

# Heisenberg Spin-½ Chain: Exact Diagonalization

Ground-state properties of the antiferromagnetic Heisenberg chain

$$
H = J \sum_{i} \mathbf{S}_i \cdot \mathbf{S}_{i+1}, \qquad J > 0,
$$

computed by exact diagonalization in Python.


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

## Plan
- [ ] Build $H$ for $N$ spins with Kronecker products (`np.kron`), periodic boundaries
- [ ] Ground-state energy per site for $N = 4, 6, \dots, 16$ (sparse Lanczos via `scipy.sparse.linalg.eigsh`)
- [ ] Benchmark: extrapolate $E_0/N$ to the Bethe-ansatz limit $\tfrac14 - \ln 2 \approx -0.443147$
- [ ] Use total $S^z$ conservation to block-diagonalize $H$
- [ ] Half-chain entanglement entropy from an SVD of the ground state

## Status
In progress. This follows my [QHO solver](https://github.com/katerynachechotka-p/qho-solver), which uses the same pipeline: build $H$ as a matrix, diagonalize, benchmark against an exact result, check convergence.
