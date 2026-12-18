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

Check by hand (two spins). Using $\mathbf{S}_1\cdot\mathbf{S}_2 = \tfrac12\left[S_{\text{tot}}(S_{\text{tot}}+1) - \tfrac34 - \tfrac34\right]$, the singlet ($S_{\text{tot}} = 0$) has energy $-\tfrac34$ and the triplet ($S_{\text{tot}} = 1$, three states) has $+\tfrac14$. tests/test_two_spin.py checks exactly this.

2. Using symmetry: total $S^z$ blocks

Write $\mathbf{S}_i\cdot\mathbf{S}_j = S^z_i S^z_j + \tfrac12\left(S^+_i S^-_j + S^-_i S^+_j\right)$.

$S^z_i S^z_j$ is diagonal: $+\tfrac14$ if the spins are parallel, $-\tfrac14$ if antiparallel.
$S^+_i S^-_j$ flips an antiparallel pair $\downarrow\uparrow \to \uparrow\downarrow$, so it never changes the number of up spins.

So $H$ commutes with $S^z_{\text{tot}}$ and splits into $N+1$ blocks, one for each number of up spins $n_\uparrow$, of size $\binom{N}{n_\uparrow}$. The ground state sits in $n_\uparrow = N/2$: for $N = 20$ that block has 184,756 states instead of $2^{20} \approx 10^6$.

In blocks.py each basis state is stored as an integer whose bits are the spins (1 = up). A pair flip is an XOR: s ^ ((1 << i) | (1 << j)).
