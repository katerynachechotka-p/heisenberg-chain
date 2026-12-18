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
