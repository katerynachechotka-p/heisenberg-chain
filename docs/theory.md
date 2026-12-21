Physics behind:
- 
We've got the chain of N interacting spin-1/2 particles (tiny magnets). The Heisenberg Hamiltonian describes how neighboring spins want to align (or anti-align). What we want to compute is groun states, the lowest-energy aragement and properties like the energy per site and entanglement.

Math relied on to work on this project:
- tensor products
- pauili matrices
- eigenvalue problems
- sparse matrices

  
1. Building H with tensor products

One spin lives in $\mathbb{C}^2$; $N$ spins live in $\mathbb{C}^{2^N}$. An operator acting on site $i$ only is

$$O_i = \underbrace{I \otimes \dots \otimes I}_{i} \otimes O \otimes \underbrace{I \otimes \dots \otimes I}_{N-i-1}.$$

This is site_op(O, i, N) in hamiltonian.py, built with np.kron. Each bond adds $S^x_i S^x_{i+1} + S^y_i S^y_{i+1} + S^z_i S^z_{i+1}$; periodic boundaries add the bond $(N-1, 0)$.


2. Using symmetry: total $S^z$ blocks

Write $\mathbf{S}_i\cdot\mathbf{S}_j = S^z_i S^z_j + \tfrac12\left(S^+_i S^-_j + S^-_i S^+_j\right)$.

- $S^z_i S^z_j$ is diagonal: $+\tfrac14$ if the spins are parallel, $-\tfrac14$ if antiparallel.
- $S^+_i S^-_j$ flips an antiparallel pair $\downarrow\uparrow \to \uparrow\downarrow$, so it never changes the number of up spins.

So $H$ commutes with $S^z_{\text{tot}}$ and splits into $N+1$ blocks, one for each number of up spins $n_\uparrow$, of size $\binom{N}{n_\uparrow}$. The ground state sits in $n_\uparrow = N/2$: for $N = 20$ that block has 184,756 states instead of $2^{20} \approx 10^6$.

In blocks.py each basis state is stored as an integer whose bits are the spins (1 = up). A pair flip is an XOR: `s ^ ((1 << i) | (1 << j))`.

3. Lanczos: only the lowest eigenvalue

Dense diagonalization costs $O(D^3)$ and stores $D^2$ numbers. We only need the ground state, so `scipy.sparse.linalg.eigsh(H, k=1, which='SA')` uses the Lanczos method: it builds a small Krylov space $\{v, Hv, H^2v, \dots\}$ using only matrix–vector products, which are cheap for a sparse $H$ (about $N$ nonzeros per row).


4. Entanglement entropy

Split the chain into a left part A and a right part B. Reshape the state vector into a matrix $M$ with rows indexed by A and columns by B, and take its SVD. The singular values $s_k$ are the Schmidt coefficients:

$$|\psi\rangle = \sum_k s_k\, |a_k\rangle |b_k\rangle, \qquad S = -\sum_k s_k^2 \ln s_k^2.$$

- Product state: one nonzero $s_k$, so $S = 0$.
- Singlet: $s_1 = s_2 = 1/\sqrt2$, so $S = \ln 2$.

For a critical chain, conformal field theory predicts $S = \tfrac{c}{3}\ln(N/\pi) + \text{const}$ for a periodic chain cut in half (Calabrese & Cardy, 2004). The Heisenberg chain has $c = 1$; scripts/entropy_scaling.py fits $c \approx 0.95$ from $N = 4$ to $12$.


5. The XXZ chain

$$H = J\sum_i \left(S^x_i S^x_{i+1} + S^y_i S^y_{i+1} + \Delta\, S^z_i S^z_{i+1}\right)$$

| Range | Phase | Check |
|---|---|---|
| $\Delta < -1$ | ferromagnet | $E_0/N = \Delta/4$ exactly |
| $-1 < \Delta \le 1$ | gapless, critical | $\Delta = 0$ maps to free fermions (Jordan–Wigner) |
| $\Delta > 1$ | gapped Néel antiferromagnet | $E_0/N \approx -\Delta/4 - 1/(4\Delta)$ for large $\Delta$ |

The large-$\Delta$ result is second-order perturbation theory: each bond of the Néel state can swap its antiparallel pair (matrix element $J/2$) at an energy cost of $\Delta$ (two neighbouring bonds become parallel), giving $-(1/2)^2/\Delta$ per bond.


6. Finite-size effects

Finite periodic chains sit below the infinite-chain energy $\tfrac14 - \ln 2 \approx -0.4431$. Conformal field theory gives the leading correction

$$\frac{E_0}{N} - e_\infty = -\frac{\pi c\, v}{6N^2} = -\frac{\pi^2}{12 N^2},$$

with central charge $c = 1$ and spin-wave velocity $v = \pi/2$. At $N = 16$ this predicts $-0.00321$; exact diagonalization gives $-0.00325$. The small extra amount comes from logarithmic corrections. tests/test_bethe.py checks this to within 5%.
