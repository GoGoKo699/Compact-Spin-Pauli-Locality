# Joint generator locality and a balanced phase gauge

[Repository overview](../README.md) · [One-axis approximation](approximate-locality.md)

## Result

Keep the reflected Gray ordering of the magnetic ladder of dimension $`d=2^m`$, but allow arbitrary basis phases, common to all generators. Set $`A_j=2S_j/d`$ for $`j=x,y,z`$. A gauge maps rank $`t`$ to $`e^{i\phi_t}|g(t)\rangle`$. Interaction locality is the maximum Pauli weight of a Hermitian sum; each approximated generator must have operator-norm error at most $`0\lt \epsilon\le1/64`$.

**Theorem.** The minimum common locality $`k`$ for approximating both transverse generators (also for all three generators) over these gauges satisfies

```math
1+\left\lceil\frac{m-1}{2}\right\rceil\le k
\le\min\left\{m,\left\lceil\frac{m-1}{2}\right\rceil+O_\epsilon(\sqrt m)\right\}.
```

In particular, $`k/m\to1/2`$ at fixed accuracy. The lower bound covers arbitrary complex basis phases; the upper bound needs real signs only. This is a result for reflected Gray labels, not all basis permutations.

## Ordinary Gray gauge

Use the convention in which $`S_+=S_x+iS_y`$ raises magnetic rank. Then the entry of $`A_y`$ raising rank by one is $`-i f(t/d)`$, where $`f(u)=\sqrt{u(1-u)}`$. Define for high-bit sets

```math
\chi_H(g)=(-1)^{\sum_{j\in H}g_j},\qquad H_h=\{h,h+1,\ldots,m-1\}.
```

An edge of carry type $`h`$ flips binary bit $`b_{h-1}`$ from zero to one, with $`b_h`$ unchanged. Gray bit $`g_{h-1}=b_{h-1}\oplus b_h`$ therefore flips from $`b_h`$ to $`1-b_h`$. Its orientation sign is $`(-1)^{b_h}=\chi_{H_h}`$. Relative to ordinary Pauli matrices (with $`Y|0\rangle=i|1\rangle`$), the decomposition is

```math
A_y=-\sum_{h=1}^m Y_{h-1}\chi_{H_h}P_h f_h.
```

The selectors $`P_h`$ and magnitudes $`f_h`$ are defined in the [one-axis model](approximate-locality.md#reflected-gray-ladder). For the bit-0 flip slice of $`A_y`$, the full-parity Walsh coefficient has magnitude $`\mathbb E f_1\ge2\mathbb E f_1^2\ge1/3`$: $`f_1\le1/2`$ and $`f_1^2=u(1-u)`$ at equispaced midpoints $`u=(2a+1)/d`$, $`0\le a\lt d/2`$. A locality-$`k\lt m`$ Pauli sum has slice degree at most $`k-1\lt m-1`$ and hence vanishing full-parity coefficient. Error $`\epsilon\lt 1/3`$ cannot remove the coefficient. Thus ordinary Gray $`A_y`$ requires full locality $`m`$, although ordinary Gray $`A_x`$ needs only $`\Theta_\epsilon(\sqrt m)`$.

## Phase-invariant joint lower bound

Let $`A_x',A_y'`$ be the generators in an arbitrary common gauge, and form $`R=A_x'+iA_y'`$. For $`m\ge2`$, fix input Gray bit $`g_0=0`$ and output Gray bit $`g_0=1`$, keeping higher bits unchanged. Denote this matrix slice by $`r(g_1,\ldots,g_{m-1})`$.

These potential edges have $`h=1`$. Raising along such an edge starts with binary bit $`b_0=0`$ and Gray bit $`g_0=b_1=\bigoplus_{j=1}^{m-1}g_j`$. Thus the chosen slice is supported exactly on even higher-bit parity, with phase-independent magnitude $`2 f_1`$. In particular,

```math
|r(g)|^2=4 f_1(g)^2\frac{1+\chi_{H_1}(g)}2.
```

For $`N=d/4=2^{m-2}`$, the supported parity class corresponds to edge ranks $`t=4j+1`$, $`0\le j\lt N`$. Its full parity coefficient is

```math
\begin{aligned}
\mathbb E_g[\chi_{H_1}(g)|r(g)|^2]
&=\frac{1}{2N}\sum_{j=0}^{N-1}4\frac{4j+1}{d}
 \left(1-\frac{4j+1}{d}\right)\\
&=\frac13+\frac1{24N^2}.
\end{aligned}
```

The equality follows from the mean squared displacement $`\frac1N\sum_{j=0}^{N-1}((j+1/4)/N-1/2)^2=1/12-1/(48N^2)`$. It holds in every phase gauge.

Suppose $`B_x,B_y`$ are locality-$`k\ge1`$ Hermitian approximants of individual error at most $`\epsilon`$. Let $`p(g)`$ be the same slice of $`B_x+iB_y`$. Only strings with $`X`$ or $`Y`$ on bit zero and $`I`$ or $`Z`$ on the rest contribute, so $`p`$ is a complex Boolean polynomial of degree at most $`k-1`$. Entrywise $`|p-r|\le2\epsilon`$, and $`|r|\le1`$. It follows pointwise that

```math
\big||p|^2-|r|^2\big|\le(2+2\epsilon)2\epsilon
=4\epsilon+4\epsilon^2<1/3.
```

If $`2(k-1)\lt m-1`$, then $`|p|^2`$ has degree less than $`m-1`$ (multiply the polynomial by its complex conjugate and multilinearize), hence its full parity coefficient vanishes. A Walsh coefficient changes by at most the uniform approximation error; this contradicts the positive target coefficient. Consequently $`2(k-1)\ge m-1`$, giving the claimed integer lower bound. For $`m=1`$, locality one is necessary and sufficient. The use of **squared magnitude**, rather than an amplitude phase, makes the obstruction gauge independent.

## Balanced real signs: matching leading upper bound

For each carry type $`h`$, partition $`H_h`$ into two disjoint sets $`C_h,D_h`$ whose cardinalities differ by at most one. Prescribe on each ladder edge of type $`h`$ the real sign $`\chi_{C_h}`$, evaluated on its (unflipped) high bits. A common gauge realizes every sign: set $`s_0=1`$ and recursively choose $`s_t=s_{t-1}\chi_{C_h}(g(t))`$. The magnetic ladder is a path, so no cycle consistency conditions arise. Let $`D`$ denote the resulting diagonal sign unitary. Then

```math
A_x'=D A_x D=\sum_h X_{h-1}\chi_{C_h}P_h f_h,
\qquad
A_y'=D A_y D=-\sum_h Y_{h-1}\chi_{D_h}P_h f_h.
```

The second identity uses $`\chi_{H_h}\chi_{C_h}=\chi_{D_h}`$. Each sign parity now involves at most $`\lceil(m-h)/2\rceil`$ high bits. Use the monotone filtered selectors $`\widetilde P_h`$ and truncated magnitudes $`\bar f_h`$ from [the one-axis upper bound](approximate-locality.md#upper-bound-a-jointly-monotone-polynomial-filter), and define

```math
B_x=\sum_h X_{h-1}\chi_{C_h}\widetilde P_h\bar f_h,
\qquad
B_y=-\sum_h Y_{h-1}\chi_{D_h}\widetilde P_h\bar f_h.
```

Each sign equals the respective product of $`Z_j`$ factors. Diagonal factors avoid the flipped bit, ensuring Hermiticity. For each axis the sign and the matrix element of $`X`$ or $`Y`$ have absolute value one, leaving the magnitude errors unchanged. Hence the same row-sum bound applies to each operator error:

```math
\|B_x-A_x'\|,\ \|B_y-A_y'\|
\le\eta+2\,2^{-K/2}\le\epsilon.
```

With $`\eta=\epsilon/2`$ and $`K=\lceil2\log_2(4/\epsilon)\rceil`$, the common locality is at most

```math
\min\left\{m,1+\left\lceil\frac{m-1}{2}\right\rceil+\deg p+K\right\},
\qquad \deg p=O(\sqrt m\log(1/\epsilon)).
```

This matches the leading term of the lower bound for fixed accuracy.

## The longitudinal generator costs no additional leading locality

The sign gauge leaves the normalized diagonal generator unchanged:

```math
A_z(g)=\frac{2\sum_{j=0}^{m-1}2^j b_j-(d-1)}{d}.
```

Keep the constant and only the highest $`K`$ binary digits of the sum. The omitted contribution is less than $`2^{1-K}`$ if any bits are omitted (zero otherwise). Each retained digit is a parity of at most the highest $`K`$ Gray bits. The diagonal operator thus has Pauli degree at most $`\min(K,m)`$; taking $`K\ge\lceil\log_2(2/\epsilon)\rceil`$ suffices. The same $`K`$ as above works, so the joint all-axis locality has the same leading $`m/2`$ as the joint transverse problem.

## Scope

The construction distributes Gray orientation parity between the two transverse axes; no gauge in this ordering can make both axes approximately sublinear in interaction locality. The results concern static Pauli sums on the full irrep with $`d=2^m`$. They neither constrain other basis permutations or larger encodings nor establish low circuit depth, small Pauli term count, an efficient physical gauge implementation, or exact spin commutation relations for the approximants.

