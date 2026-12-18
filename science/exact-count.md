# Exact counts and an encoding-independent obstruction

All operators and errors use the [compact-spin model](model.md). This section determines exact Pauli support, not the minimum circuit size for their exponentials.

## 1. A rational transition forces many exact Pauli coefficients

**Theorem.** For $`d=2^m`$, any real signed computational-basis permutation of the spin ladder gives each of the transverse operators $`A_x`$ and $`A_y`$ at least $`d/2=2^{m-1}`$ nonzero Pauli coefficients, including a coefficient of support size $`m`$.

The center edge has ladder coefficient $`f(1/2)=1/2`$. It is the only rational nonzero edge coefficient. To prove uniqueness, suppose $`1\leq t\leq d-1`$ and $`t(d-t)`$ is a square. Write $`t=2^a u`$ with $`u`$ odd and $`0\leq a\leq m-1`$. Then

```math
t(d-t)=2^{2a}u(2^{m-a}-u).
```

The two odd factors are coprime, because their greatest common divisor divides a power of two. Their product being a square forces each to be an odd square. The sum of two odd squares is congruent to 2 modulo 8, whereas their sum here is $`2^{m-a}`$. Hence $`m-a=1`$, which requires $`u=1`$ and $`t=d/2`$.

Now take any real signed permutation. Let $`x,y`$ be the labels of the center edge, and $`v=x\oplus y\ne 0`$. For each mask $`w`$ such that $`w\cdot v=0`$ modulo two, $`P(v,w)`$ is real and symmetric and has entries equal to $`+1`$ or $`-1`$ between any labels separated by $`v`$. The Pauli coefficient of $`A_x`$ is a signed sum of precisely the ladder edge coefficients with XOR mask $`v`$, multiplied by $`2/d`$. In this sum the center edge occurs once and contributes a nonzero rational number. All other edges have coefficients that are rational multiples of irrational square roots of squarefree positive integers.

Distinct squarefree radicals, including $`1`$, are linearly independent over the rationals. For example, one can work in the multiquadratic number field on the primes occurring in these squarefree integers and use its basis of squarefree products of the prime radicals. Collecting all equal squarefree radicals cannot cancel the nonzero rational component. Thus the coefficient of every such $`P(v,w)`$ is nonzero. There are $`2^{m-1}`$ masks orthogonal to the nonzero $`v`$. The choice $`w`$ equal to the bitwise complement of $`v`$ has disjoint supports and Pauli weight $`m`$.

The argument for $`A_y`$ is identical except that the useful Pauli strings have odd integer overlap with $`v`$. They are purely imaginary and antisymmetric, as are the target entries. Each orientation pair again contributes a real signed term to the trace, and the rational center contribution cannot cancel. There are $`2^{m-1}`$ such masks. At least one has full Pauli weight: take the complement of $`v`$ and add one bit in the support of $`v`$.

The rational argument uses real signs. If arbitrary complex phases are permitted, the coefficients need not be rational multiples of the same squarefree radicals. The theorem makes no exact-count assertion for that more general model.

## 2. Exact count in ordinary binary

For an integer $`h`$ between 1 and $`m`$, consider the ladder edges whose index $`t`$ is divisible by $`2^{h-1}`$ but not by $`2^h`$. Write

```math
t=2^h l+2^{h-1},\qquad 0\leq l\lt 2^{m-h}.
```

These are precisely the edges with XOR mask $`v_h=2^h-1`$. The two low $`h`$-bit endpoint patterns are complementary: one has its high bit one and all lower bits zero, the other has the reverse pattern. Denote the first pattern by $`p_h`$ and the second by $`\bar p_h`$. The unchanged upper register is $`l`$. Define the upper-register function

```math
f_h(l)=f\!\left(\frac{l+1/2}{2^{m-h}}\right).
```

For $`A_x`$, the contribution from mask $`v_h`$ is $`X^{v_h}F_h`$, where $`F_h`$ is diagonal with value

```math
F_h=(\mathbf1_{p_h}+\mathbf1_{\bar p_h}) f_h.
```

The product commutes with the flip, so it is Hermitian. The function of the lower $`h`$ bits has the Walsh expansion

```math
\mathbf1_{p_h}(b)+\mathbf1_{\bar p_h}(b)
=\sum_{w:\lvert w\rvert\,\mathrm{even}}2^{1-h}
(-1)^{w\cdot p_h}(-1)^{w\cdot b}.
```

It has exactly $`2^{h-1}`$ nonzero coefficients and one-norm 1.

### The upper-register Walsh support

Write $`r=m-h`$. When $`r=0`$, the upper function is constant $`1/2`$ and has one coefficient. Otherwise, introduce signs $`s_j=(-1)^{l_j}`$ on its $`r`$ bits and positive coefficients $`c_j=2^{j-r}`$ for $`0\leq j\lt r`$. Then

```math
z=\sum_{j=0}^{r-1}c_js_j,\qquad
f_h=\frac12\sqrt{1-z^2},\qquad
\sum_jc_j=1-2^{-r}\lt 1.
```

We can use the absolutely convergent expansion

```math
\sqrt{1-z^2}=1-\sum_{q=1}^{\infty}a_qz^{2q},
\qquad
a_q=\frac{1}{2q-1}\frac{\binom{2q}{q}}{4^q}\gt 0.
```

Expand $`z^{2q}`$ in the signs and reduce each even power of a sign to 1. All resulting Walsh coefficients are nonnegative, because all $`c_j`$ are positive. Every term uses an even-size subset of signs. For any nonempty even subset $`W`$, picking every member once in the power $`q=\lvert W\rvert/2`$ gives a strictly positive coefficient of that subset. Consequently:

- Every odd-subset Walsh coefficient of $`f_h`$ is zero.
- Every nonempty even-subset coefficient of $`f_h`$ is strictly negative.
- The constant coefficient is strictly positive, being the average of the positive function $`f_h`$.

Thus $`f_h`$ has exactly $`2^{r-1}`$ nonzero Walsh coefficients for $`r\geq 1`$. Combining the disjoint lower and upper registers and multiplying by the flip yields $`2^{h-1}2^{m-h-1}=2^{m-2}`$ Pauli terms at every $`h\lt m`$. At $`h=m`$ there are $`2^{m-1}`$ terms. Distinct flip masks give disjoint Pauli supports. Therefore

```math
\boxed{L_x=(m+1)2^{m-2}.}
```

For $`m=1`$, the expression equals one, as it should.

### The other two axes

For $`A_y`$, use $`iX^{v_h}F_h'`$ with

```math
F_h'=(\mathbf1_{p_h}-\mathbf1_{\bar p_h}) f_h.
```

The lower selector is antisymmetric under the flip, so this term is Hermitian. Its Walsh coefficients are instead supported on the odd lower subsets, again with magnitudes $`2^{1-h}`$. The upper expansion is unchanged. Hence

```math
L_y=(m+1)2^{m-2}.
```

The supports of $`A_x`$ and $`A_y`$ are disjoint: their Pauli strings have respectively even and odd numbers of $`Y`$ factors. The diagonal generator is

```math
A_z=-\sum_{j=0}^{m-1}\frac{2^j}{d}Z_j,
```

so its exact count is $`L_z=m`$ and it is disjoint from both transverse supports.

Under reflected Gray encoding, a CNOT circuit permutes the computational basis, and Clifford conjugation maps each Pauli to a signed Pauli bijectively. Therefore the exact counts of all three operators are **identical** in ordinary binary and reflected Gray. The Pauli weights need not coincide.

## 3. A two-site Heisenberg count

Consider nonzero isotropic exchange between two equal spins,

```math
H=S_x\otimes S_x+S_y\otimes S_y+S_z\otimes S_z.
```

Overall scalar normalization does not change its Pauli support. For ordinary binary or reflected Gray on both sites, the three tensor-product contributions have disjoint Pauli support. The exact term count of the exchange Hamiltonian at full width is therefore

```math
\boxed{
N_H=2\big[(m+1)2^{m-2}\big]^2+m^2
=\frac{(m+1)^2 d^2}{8}+m^2.}
```

For the first few cases:

| $`m`$ | $`S`$ | $`L_x=L_y`$ | $`L_z`$ | $`N_H`$ |
|---:|---:|---:|---:|---:|
| 1 | 1/2 | 1 | 1 | 3 |
| 2 | 3/2 | 3 | 2 | 22 |
| 3 | 7/2 | 8 | 3 | 137 |
| 4 | 15/2 | 20 | 4 | 816 |
| 5 | 31/2 | 48 | 5 | 4633 |

In particular this gives analytical scaling $`\Theta(S^2\log^2 S)`$ along the subsequence $`2S+1=2^m`$. Lötstedt and Yamanouchi (see [related work](../references/RELATED_WORK.md)), Section II.3 and Appendix A, study term counts of compact higher-spin exchange Hamiltonians, reporting a finite-range empirical scaling rather than an analytical formula. They explicitly report 22 terms at $`S=3/2`$, consistent with the exact expression here. Their padded dimensions are outside the present formula.

For general real signed permutations an additional lower bound follows. Every diagonal $`A_z`$ has $`d`$ distinct diagonal entries. If its nonzero Walsh masks did not span the full $`m`$-dimensional binary space, translation by a nonzero vector orthogonal to all of them would preserve every entry, contradicting distinctness. Thus $`L_z\geq m`$. Since real and imaginary transverse supports remain disjoint and longitudinal terms are diagonal, the corresponding full-width two-site exchange has at least

```math
N_H\geq 2(d/2)^2+m^2
```

Pauli terms even when the two registers use different real signed permutation encodings. This lower bound need not be tight.

## 4. Pauli one-norm

The sign structure of $`f_h`$ established above gives more than a count. Let $`\widehat f_h(\varnothing)`$ be its constant coefficient. Since every nonconstant nonzero Walsh coefficient is negative,

```math
\sum_W\lvert\widehat f_h(W)\rvert
=2\widehat f_h(\varnothing)-f_h(s_0=\cdots=s_{r-1}=1)
\leq 1.
```

Here $`0\lt f_h\leq1/2`$. The lower selectors for both axes each have one-norm 1, and multiplication by the flip does not change coefficient magnitudes. Summing all $`m`$ carry masks gives

```math
\boxed{\|A_x\|_{P,1}\leq m,\qquad \|A_y\|_{P,1}\leq m,}
```

where $`\|\cdot\|_{P,1}`$ denotes the Pauli one-norm defined in the model. It is invariant under the CNOT basis change to reflected Gray.

This bound and the constructive carry decomposition are the starting point for the [polynomial-size approximate representation](sparse-approximation.md). The exact count need not survive a fixed approximation error.

[Return to the model](model.md) · [References](../references/RELATED_WORK.md)
