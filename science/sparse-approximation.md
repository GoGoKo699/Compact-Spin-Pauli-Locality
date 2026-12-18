# Polynomial-size approximate Pauli representations

The [exact count](exact-count.md) grows exponentially in register size for both binary and reflected Gray. This page demonstrates that exact term count and approximate term count are very different resources. The approximation uses the same full-width register and achieves a uniform operator-norm error for a normalized transverse spin generator.

## Result

Given $`m\geq 1`$, $`0\lt \epsilon\lt 1`$ and $`0\lt \delta\lt 1`$, there is a randomized classical algorithm which produces a Hermitian Pauli sum $`B`$ for $`A_x`$ or $`A_y`$, under ordinary binary or ordinary reflected Gray encoding, such that

```math
\Pr\!\left[\|B-A_j\|\leq\epsilon\right]\geq1-\delta
\qquad (j=x\ \text{or}\ y).
```

It uses at most

```math
O\!\left(\frac{m^2(m+\log(1/\delta))}{\epsilon^2}\right)
```

Pauli samples and polynomial classical work in $`m,1/\epsilon,\log(1/\delta)`$. Repeated Pauli strings can be combined into one term; the number of nonzero terms is at most the number of samples. At fixed error and failure probability the term count is $`O(m^3)`$, whereas every exact real signed permutation requires at least $`2^{m-1}`$ transverse terms. This does not constrain the locality of the sampled terms.

## 1. Approximate only the amplitudes

Recall the binary decomposition by carry mask. For the mask $`v_h=2^h-1`$, $`1\leq h\leq m`$, the diagonal selector on the lower bits is multiplied by an amplitude acting on $`r=m-h`$ upper bits:

```math
f_h=\frac12\sqrt{1-z_h^2},\qquad
z_h=\sum_{j=0}^{r-1}c_jZ_j,\qquad c_j=2^{j-r}.
```

The $`Z_j`$ here denote the upper-register coordinates. Write $`R_h=\sum_j c_j=1-2^{-r}`$. For $`r=0`$, set $`z_h=0`$ and $`R_h=0`$.

Use the truncated binomial expansion

```math
f_h^{(K)}=\frac12\left(I-\sum_{q=1}^{K}a_q z_h^{2q}\right),
\qquad a_q=\frac{1}{2q-1}\frac{\binom{2q}{q}}{4^q}.
```

The coefficients are positive and sum to 1 as $`K\to\infty`$. The bound $`a_q\leq q^{-3/2}`$ follows from the elementary estimate

```math
\frac{\binom{2q}{q}}{4^q}
=\prod_{j=1}^{q}\left(1-\frac1{2j}\right)
\leq\exp\left(-\frac12\sum_{j=1}^{q}\frac1j\right)
\leq\frac1{\sqrt{q+1}}.
```

Since $`\|z_h\|=R_h\leq 1`$, the amplitude error is uniform in $`h`$ and $`m`$:

```math
\|f_h-f_h^{(K)}\|
\leq \frac12\sum_{q\gt K}a_q
\leq \frac1{\sqrt{K}}.
```

Do not truncate the exact lower-bit carry selector. Replace only each upper amplitude by this polynomial, obtaining a Hermitian target $`A_j^{(K)}`$ with the same weighted-path support as $`A_j`$. Every row has at most two possible ladder entries. Each changes by at most $`1/\sqrt{K}`$ in magnitude. By symmetry (or the maximum row/column sum bound),

```math
\|A_j-A_j^{(K)}\|\leq\frac{2}{\sqrt{K}}.
```

Choose $`K=\lceil 16/\epsilon^2\rceil`$ to make this error at most $`\epsilon/2`$. Crucially, the bound does not grow with $`m`$: a row contains two edges, not all $`m`$ carry contributions.

## 2. A signed Pauli mixture that is cheap to sample

We can sample a signed Pauli expansion of $`A_j^{(K)}`$ *before* collecting duplicate terms, avoiding enumeration of the exponentially large exact expansion. The total unsigned weight of this mixture is bounded by

```math
\begin{aligned}
\lambda_h&=\frac12\left(1+\sum_{q=1}^K a_q R_h^{2q}\right)\leq1,\\
\lambda&=\sum_{h=1}^m\lambda_h\leq m.
\end{aligned}
```

The reason is that the lower selector has Walsh one-norm 1, while the sum of the absolute weights in the uncollected power expansion of $`z_h^{2q}`$ is $`R_h^{2q}`$.

The following sampling procedure exactly realizes this mixture:

1. Draw a carry index $`h`$ with probability $`\lambda_h/\lambda`$.
2. Draw a uniformly random subset $`w`$ of the lower $`h`$ bits of even cardinality for $`A_x`$ or odd cardinality for $`A_y`$. The corresponding lower selector coefficient has sign $`(-1)^{w\cdot p_h}`$, with $`p_h`$ the endpoint pattern defined in the exact-count proof. Generate the first $`h-1`$ subset bits freely, and set the last bit by parity.
3. Given $`h`$, sample $`q\in\{0,\ldots,K\}`$ with weights proportional to $`1`$ at $`q=0`$ and $`a_q R_h^{2q}`$ at $`q\geq1`$. Use positive sign for $`q=0`$, negative sign otherwise.
4. If $`q\gt 0`$, independently sample $`2q`$ upper-register indices with probabilities $`c_j/R_h`$. Take their XOR to form a $`Z`$ mask; repeated indices cancel because $`Z_j^2=I`$. When $`R_h=0`$, only $`q=0`$ can be selected.
5. Multiply the lower and upper diagonal Pauli masks by the carry flip $`X^{v_h}`$ for $`A_x`$, or by $`iX^{v_h}`$ for $`A_y`$. Convert the product to the Hermitian Pauli convention, absorbing its real sign into the sampled sign.

The last step never gives an imaginary overall coefficient. For $`A_x`$ the number of overlapping flipped and diagonal bits is even; for $`A_y`$ it is odd and the extra factor of $`i`$ makes the string Hermitian.

Let $`P`$ be the resulting standard Hermitian Pauli string and $`s\in\{-1,+1\}`$ the total sign. The random matrix

```math
Y=\lambda sP
```

satisfies $`\|Y\|=\lambda`$ and $`\mathbb E[Y]=A_j^{(K)}`$ by expanding the actual sampling distributions. No Pauli coefficient list is needed.

### Classical resource accounting

All $`c_j,R_h,a_q`$ are rational. In fact $`a_q`$ is dyadic, since $`a_q=C_{q-1}/2^{2q-1}`$ with $`C_{q-1}`$ a Catalan number. Thus all carry and Taylor weights can be computed with integer bit lengths polynomial in $`m,K`$. The conditional draws can use integer-weighted sampling with rejection from a sufficiently large binary interval, with bounded expected rejection overhead. Each sample takes at most $`2K`$ upper-index draws and $`O(m)`$ bits to describe the final Pauli. Precomputation of all $`m(K+1)`$ carry/Taylor weights is polynomial, and the algorithm does not loop over the $`d`$ ladder levels. This establishes a polynomial expected classical bit-complexity construction, including weight generation, rather than merely existence of a small expansion.

Reflected Gray requires only the additional classical conjugation of each Pauli by the fixed linear CNOT encoding. This changes its weight but no coefficient magnitude or error.

## 3. Matrix concentration

Take $`N`$ independent samples $`Y_1,\ldots,Y_N`$ as above and output

```math
B=\frac1N\sum_{a=1}^N Y_a.
```

The expectation is $`A_j^{(K)}`$, and the centered summands have norm at most $`2\lambda`$. Matrix Hoeffding concentration for independent Hermitian random matrices in dimension $`d`$ gives, for a numerical constant $`C\gt 0`$,

```math
\Pr\!\left[\|B-A_j^{(K)}\|\gt u\right]
\leq 2d\exp\left(-\frac{Nu^2}{C\lambda^2}\right).
```

This is the standard two-sided self-adjoint matrix tail bound (matrix Hoeffding; see [related work](../references/RELATED_WORK.md)); the prefactor is the matrix dimension, not its square. Taking $`u=\epsilon/2`$ and choosing

```math
N\geq \frac{4C\lambda^2}{\epsilon^2}\log\frac{2d}{\delta}
```

makes the probability of excessive sampling error at most $`\delta`$. With the deterministic series error from Section 1, the triangle inequality establishes the announced operator error. Because $`d=2^m`$ and $`\lambda\leq m`$, the sample bound is polynomial in the compact register size. The uncollected sampled Pauli one-norm is also at most $`\lambda`$.

## 4. Consequences and limits

The same scheme applies to both transverse axes independently. To approximate both jointly with failure probability at most $`\delta`$, use failure parameter $`\delta/2`$ for each. The diagonal binary $`A_z`$ already has exactly $`m`$ terms, and its Gray image has the same count.

For a two-site normalized exchange $`\mathcal H=\sum_{j=x,y,z}A_j\otimes A_j`$, replacing axes by individual norm-accurate approximants satisfies

```math
\|B_j\otimes B_j-A_j\otimes A_j\|
\leq 2\epsilon+\epsilon^2,
```

since $`\|A_j\|\leq1`$. Summing over the three axes bounds the exchange error by $`3(2\epsilon+\epsilon^2)`$; keeping $`A_z`$ exact removes one contribution. The tensor products multiply the individual term counts, giving polynomial-size approximate exchange expansions at fixed normalized accuracy. This is not the unnormalized large-spin error.

There is a direct circuit interpretation if using product formulas. On a device with unrestricted two-qubit connectivity, a weight-$`k`$ Pauli rotation can be implemented by local basis changes and a parity compute/uncompute using $`2(k-1)`$ CNOT gates for $`k\geq1`$. For any particular sampled $`B`$, its exponential can be approximated by first-order product formulas. Writing $`B=\sum_a B_a`$ as the sampled signed terms, $`\sum_a\|B_a\|\leq\lambda`$; for normalized time $`\tau`$ and $`R`$ steps, the usual commutator bound gives total product-formula error at most

```math
\frac{\tau^2}{2R}\sum_{a\lt b}\|[B_a,B_b]\|
\leq \frac{\tau^2\lambda^2}{2R}.
```

The resulting construction uses $`NR`$ Pauli rotations and at most $`2mNR`$ CNOTs before possible cancellations. Together with the Duhamel approximation bound $`|\tau|\epsilon`$, this gives an explicit polynomial-cost route for fixed normalized time, operator error and failure probability. It is not a claim of optimal Trotter order, routing cost, native gate count or experimental advantage.

The fixed-locality constructions in [approximate locality](approximate-locality.md) and the sampling algorithm optimize different resources. The former can have many coefficients, and the latter can have high-weight coefficients. For the ordinary Gray X axis, the [joint-resource analysis](joint-resources.md) establishes the approximate locality–sparsity frontier up to constants in the degree and exponent and polynomial prefactors. Other encodings and simultaneous phase-optimized generators are not covered by that frontier. Exponential *exact* Pauli support does not imply exponential approximate Hamiltonian simulation cost.

[Return to the model](model.md) · [Exact counts](exact-count.md) · [References](../references/RELATED_WORK.md)
