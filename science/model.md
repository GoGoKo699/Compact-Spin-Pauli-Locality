# Model and resources

## Spin and compact register

Consider one irreducible spin of size $`S`$, with angular-momentum generators $`S_x,S_y,S_z`$ in units where the reduced Planck constant is one. We focus on the full-width subsequence

```math
d=2S+1=2^m,\qquad S=\frac{2^m-1}{2},\qquad m\geq 1.
```

This spin has exactly the dimension of an $`m`$-qubit register. Every register state represents a physical spin state; no padding states, penalty terms or ancillary qubits are needed for its encoding. The magnetic eigenstates are labeled $`t=0,\ldots,d-1`$, so their respective $`S_z`$ eigenvalues are $`t-S`$. Normalize the generators as

```math
A_x=\frac{2S_x}{d},\qquad A_y=\frac{2S_y}{d},\qquad A_z=\frac{2S_z}{d}.
```

Each generator has norm $`(d-1)/d\lt 1`$. In the conventional ladder phase convention the only nonzero off-diagonal entries of the transverse generators are, for $`1\leq t\leq d-1`$,

```math
\begin{aligned}
(A_x)_{t,t-1}&=(A_x)_{t-1,t}=f(t/d),\\
(A_y)_{t,t-1}&=-i f(t/d),\qquad (A_y)_{t-1,t}=i f(t/d),\\
f(u)&=\sqrt{u(1-u)}.
\end{aligned}
```

The longitudinal generator is diagonal:

```math
(A_z)_{tt}=\frac{2t-d+1}{d}.
```

In particular the maximum ladder coefficient is exactly $`1/2`$, at $`t=d/2`$. The raising operator is $`A_x+iA_y`$.

## Encodings

The computational-basis encodings studied here have the form

```math
V|t\rangle =e^{i\theta_t}|b(t)\rangle,
```

where $`b`$ is a bijection from the $`d`$ ladder positions to $`m`$-bit words. The encoded generator is $`VA_jV^\dagger`$. The choice of phases is part of the encoding.

- In a **real signed permutation**, the phase factor is either $`+1`$ or $`-1`$ at each ladder position. Our general exact-support theorem applies to all such permutations.
- In **ordinary binary**, $`b(t)`$ is the usual binary representation of $`t`$ with little-endian bits $`b_j`$.
- In **reflected Gray**, the bit $`g_j=b_j\oplus b_{j+1}`$, with $`b_m=0`$. This is a reversible linear transformation of the binary labels, realized by CNOT gates. Unless specified otherwise, both ordinary encodings use the conventional ladder phases.

The locality results explicitly distinguish the ordinary phase convention from optimization over phases for fixed Gray labels. They are not lower bounds over arbitrary complex isometries, general changes of basis, or larger registers.

## Pauli expansion

Write $`m`$-bit masks $`v,w\in\{0,1\}^m`$. For bitstrings, the dot product in expressions such as $`w\cdot v`$ is modulo two. For the phase of a Pauli string let $`r=\sum_j v_j w_j`$ be the **integer** overlap size. Define

```math
P(v,w)=i^r X^v Z^w,
\qquad X^v=\bigotimes_{j=0}^{m-1}X_j^{v_j},
\qquad Z^w=\bigotimes_{j=0}^{m-1} Z_j^{w_j}.
```

These are Hermitian Pauli strings; $`r`$ counts the number of $`Y`$ factors. Their matrix elements vanish unless the labels differ by mask $`v`$. Every Hermitian operator $`B`$ has a unique expansion

```math
B=\sum_{v,w}\widehat B(v,w)P(v,w),\qquad
\widehat B(v,w)=d^{-1}\mathrm{Tr}[P(v,w)B].
```

Three distinct resources will be used:

| Resource | Definition |
|---|---|
| Exact term count | Number of nonzero coefficients in this expansion |
| Pauli one-norm | $`\sum_{v,w}\lvert\widehat B(v,w)\rvert`$ |
| Pauli locality | Maximum support size $`\lvert v\cup w\rvert`$ of any nonzero term |

For two-site Hamiltonians the expansion is over the Pauli strings on both compact registers.

## Approximate control

For a specified encoding and normalized target $`A`$, an approximate Pauli Hamiltonian $`B`$ is required to be Hermitian and satisfy

```math
\|B-A\|\leq\epsilon,
```

where the norm is the operator norm. A $`k`$-local Hamiltonian is one whose maximum Pauli weight is at most $`k`$, regardless of the number of terms or how far apart the qubits are on a device. A sparse Hamiltonian has few nonzero Pauli terms, regardless of their weights. Neither resource, by itself, is a theorem about native circuit cost.

This is a uniform guarantee over all normalized input states, not an average-case matrix error. It implies an evolution error at normalized time $`\tau`$ by the Duhamel formula:

```math
\|e^{-i\tau A}-e^{-i\tau B}\|\leq |\tau|\epsilon.
```

For the unnormalized generator $`S_j=d A_j/2`$, the equivalent normalized time is $`\tau=d t_{\mathrm{phys}}/2`$ in units of the corresponding coupling. A fixed normalized error therefore does **not** guarantee fixed absolute accuracy for physical times independent of $`d`$ as $`S`$ increases.

Read next: [exact Pauli counts](exact-count.md), [approximate locality](approximate-locality.md), and [sparse approximations](sparse-approximation.md).
