# Joint Pauli sparsity and interaction locality

[Model](model.md) · [Single-generator locality](approximate-locality.md) · [Sparse approximation](sparse-approximation.md)

**Theorem.** For ordinary reflected Gray $`A_x=2S_x/2^m`$ at operator error $`\epsilon=1/64`$, any Hermitian Pauli sum of locality $`k`$ and at most $`P`$ terms satisfies

```math
k=\Omega(\sqrt m),\qquad (k-1)\log(P+1)=\Omega(m).
```

Conversely, for every integer scale $`\lceil\sqrt m\rceil\le K\le m`$ there is an approximant with locality $`O(K)`$ and at most $`m^{O(1)}\exp(O(m/K))`$ terms, using signed Pauli sampling at fixed success probability. Constants are independent of $`m,K`$ at the fixed error; locality is always at most $`m`$. We do not assert $`k=K`$ exactly.

| Constraint | Necessary and achievable scale |
|---|---|
| Locality at most a sufficiently large constant times $`\sqrt m`$ | Term count $`\exp(\Theta(\sqrt m))`$ |
| Polynomial term count | Locality $`\Theta(m/\log m)`$ (some fixed polynomial exponent suffices) |

For $`m=1`$ a single weight-one Pauli is exact.

## Lower bound

Let $`n=m-1\ge1`$. Only the central transition flips Gray bit $`m-1`$ and its matrix element is $`1/2`$. Fix its initial flipped bit. A contributing string has $`X`$ or $`Y`$ on that bit and only $`I`$ or $`Z`$ elsewhere. Taking the real part of the slice, multiplying by two and complementing selected bits gives a polynomial $`b(z)`$ of degree $`D\le k-1`$ with at most $`P`$ Fourier terms, satisfying $`|b(z)-\mathrm{AND}(z)|\le\eta=1/32`$ on signs. AND is one only at the all-plus assignment. Degree zero is impossible. Write $`L=\sum_S|b_S|`$ for its coefficient one-norm. The all-plus value, Parseval and Cauchy-Schwarz give $`1-\eta\le L\le(1+\eta)\sqrt P`$.

The Boolean degree-weight tradeoff is established prior work ([Bogdanov and Williamson](https://doi.org/10.4230/LIPIcs.ICALP.2017.53), [Huang and Viola](https://eccc.weizmann.ac.il/report/2019/085/)). Here is a self-contained constant-error specialization. For $`u\in[-1,1]`$ sample independent signs of mean $`u`$ and define

```math
q(u)=\mathbb E[b(z)]=\sum_{j=0}^D a_j u^j,\qquad a_j=\sum_{|S|=j}b_S.
```

Independence suffices even if $`b`$ is not symmetric; $`\sum_j|a_j|\le L`$. The mean AND value is $`((1+u)/2)^n`$, so $`|q(u)-((1+u)/2)^n|\le\eta`$ and $`|q|\le1+\eta`$. The two points $`1,1-2/n`$ lie in the interval even for $`n=1`$, and their difference in $`q`$ is at least $`1-e^{-1}-2\eta>1/2`$. The mean value theorem and Markov's inequality give $`D^2\ge n/[4(1+\eta)]`$.

Set $`r=\max(1,\lceil\log_8(8L/\eta)\rceil)`$. If $`r>D`$ then $`Dr\ge D^2\ge n/[4(1+\eta)]`$. Otherwise let $`a=r/(8eD)`$ and $`q_r`$ be the degree-$`r`$ Taylor truncation at one. On $`[1-a,1]`$,

```math
|q-q_r|\le L\sum_{l>r}\binom Dl a^l
\le L\sum_{l>r}\frac{(Da)^l}{l!}
\le L\sum_{l>r}8^{-l}\le\eta.
```

We used $`l!\ge(l/e)^l`$. If $`a\lt 2/n`$, then $`Dr>nr^2/(16e)\ge n/(16e)`$. Otherwise both points lie in the Taylor interval: their difference for $`q_r`$ is at least $`1-e^{-1}-4\eta>1/2`$, and $`|q_r|\le1+2\eta`$. Markov on the length-$`a`$ interval gives

```math
\frac n4\le\|q_r'\|_\infty
\le\frac{2r^2}{a}(1+2\eta)=16eDr(1+2\eta).
```

Thus always $`Dr\ge n/[64e(1+2\eta)]`$. Our definition of $`r`$, $`L\le(1+\eta)\sqrt P`$, and $`\eta=1/32`$ give $`r\le6\log(P+1)`$ for integer $`P\ge1`$ (natural logarithm). Hence

```math
(k-1)\log(P+1)\ge\frac{m-1}{384e(1+2/32)}.
```

The slice proof uses neither positive coefficients nor average-case approximation. Its lower bound even persists for arbitrary phases on the same Gray ordering by aligning the phase of the unique nonzero central entry before taking the real part. The upper construction uses ordinary phases.


## Adjustable monotone filter

Fix $`K`$ as in the theorem, put $`a=\lceil K^2/m\rceil`$, $`y(s)=(1-s/m)^a`$ and $`\Delta=1-(1-1/m)^a\ge a/(2m)`$. Here $`1\le a\le m`$; the last inequality follows from $`1-e^{-v}\ge v/2`$ on $`[0,1]`$. For the Chebyshev polynomial $`T_r`$ set

```math
Q_r(x)=\frac{1-T_r(1-2x)}{2r^2x},\qquad Q_r(0)=1.
```

The apparent singularity is removable: this polynomial has degree $`r-1`$. At $`x=\sin^2\theta`$ with $`0\le\theta\le\pi/2`$,

```math
Q_r(x)=\left(\frac{\sin(r\theta)}{r\sin\theta}\right)^2,\qquad
0\le Q_r(x)\le\min\left(1,\frac{1}{r^2x}\right).
```

For $`0\le x\le1/(16r^2)`$, $`r\theta\le1/2`$ and $`\sin(r\theta)\ge2r\theta/\pi`$. Since $`\sin\theta\le\theta`$, $`Q_r(x)^2\ge16/\pi^4`$ on that interval. Therefore

```math
\int_0^1 Q_r(x)^2\,dx\ge \frac1{\pi^4 r^2},\qquad
\int_\Delta^1 Q_r(x)^2\,dx\le\frac1{r^4\Delta}.
```

Choose $`\xi=\epsilon/4=1/256`$,

```math
r=\left\lceil\frac{\pi^2}{\sqrt{\xi\Delta}}\right\rceil,\qquad
F(v)=\frac{\int_{1-v}^1 Q_r(x)^2\,dx}{\int_0^1 Q_r(x)^2\,dx},\qquad
p(s)=F(y(s)).
```

The polynomial $`F`$ is increasing from zero to one on $`[0,1]`$ with degree at most $`R=2r-1`$. Thus $`p`$ decreases nonnegatively on $`[0,m]`$, $`p(0)=1`$, and $`p(1)\le\pi^4/(r^2\Delta)\le\xi`$. Since $`K^2/m\le a\le2K^2/m`$ and $`r\le1+\pi^2\sqrt{2m/(\xi a)}`$, we have $`R=O(m/K)`$ and $`\deg p\le aR=O(K)`$.

### Fourier one-norm

Let $`\|f\|_A`$ be the sum of absolute Fourier coefficients of a Boolean sign function. It is submultiplicative because multiplying characters XORs masks. For prefix weight $`s_l=\sum_{j=0}^{l-1}g_j`$ and $`z_j=(-1)^{g_j}`$,

```math
1-s_l/m=1-l/(2m)+\frac1{2m}\sum_{j=0}^{l-1}z_j,\qquad
\|1-s_l/m\|_A=1 .
```

Thus $`\|y(s_l)\|_A\le1`$. Interpolating $`F`$ at points $`j/R`$,

```math
F(v)=\sum_{j=0}^R F(j/R)
\frac{\prod_{i\ne j}(v-i/R)}{\prod_{i\ne j}((j-i)/R)} .
```

Each interpolation-product numerator factor at $`v=y(s_l)`$ has one-norm at most two, the denominator magnitude is $`R^{-R}j!(R-j)!`$, and $`|F(j/R)|\le1`$. Hence

```math
\|p(s_l)\|_A\le\sum_{j=0}^R\frac{2^R R^R}{j!(R-j)!}
=\frac{(4R)^R}{R!}\le(4e)^R .
```

This bounds even the unsigned weight of the uncollected signed product expansion; its exponent scales as $`R=O(m/K)`$, not as $`\deg p=O(K)`$.

## Weighted-ladder approximation and sampling

With the exact Gray selectors and edge magnitudes from [approximate locality](approximate-locality.md), approximate the selectors by $`\widetilde P_1=1`$, $`\widetilde P_h=p(s_{h-2})-p(s_{h-1})`$ for $`h\ge2`$. Retain $`J=18`$ highest binary bits (or all if fewer) to obtain $`\bar f_h`$, depending on at most $`J`$ upper Gray bits, independent of the flipped bit, in $`[0,1/2]`$ and within error $`2^{-J/2}`$ of $`f_h`$. Its Fourier one-norm is at most $`2^{J/2}/2`$ by Parseval. Define

```math
A^{\mathrm{low}}=\sum_{h=1}^m X_{h-1}\widetilde P_h\bar f_h .
```

Each diagonal factor is independent of its flipped bit. The nonnegative prefix differences telescope, giving total selector error at most $`2\xi`$ and approximate selector mass at most two at each row. The same row-sum argument gives

```math
\begin{aligned}
\|A_x-A^{\mathrm{low}}\|&\le\xi+2\,2^{-J/2}\le\epsilon/2,\\
\mathrm{locality}(A^{\mathrm{low}})&\le1+aR+J,\\
\lambda&=m\,2^{J/2}(4e)^R.
\end{aligned}
```

Here $`\lambda`$ bounds the total unsigned weight of an uncollected signed Hermitian Pauli mixture. Repeated Boolean variables may cancel but cannot increase any term's degree.


### Explicit signed sampling

Without enumerating all Fourier characters:

1. Select the mask index $`h`$ by its unsigned expansion weight. For $`h\ge2`$, choose one of the two prefix terms in $`\widetilde P_h`$ by its unsigned weight and retain its sign.
2. For a prefix term choose interpolation summand $`j`$ with unsigned weight $`|F(j/R)|R^R\prod_{i\ne j}(1+i/R)/[j!(R-j)!]`$; retain the denominator sign.
3. In each factor $`y(s_l)-i/R`$, choose $`y(s_l)`$ with weight one or the negative constant with weight $`i/R`$. For a chosen $`y(s_l)`$, sample $`a`$ independent linear terms from $`1-s_l/m`$ with weights $`1-l/(2m)`$ for identity and $`1/(2m)`$ per prefix bit. These sum to one. XOR their masks.
4. Sample from the at-most-$`2^J`$ Walsh terms of $`\bar f_h`$ by absolute coefficient and sign. Multiply the characters and the flip; all are Hermitian and have weight at most $`1+aR+J`$.

Products' weights multiply and alternatives' weights add; omit zero-weight choices. Let $`\lambda_0\le\lambda`$ be the mixture's actual total unsigned weight. Its signed Pauli $`sP`$ yields $`Y=\lambda_0sP`$ with expectation $`A^{\mathrm{low}}`$ and norm $`\lambda_0`$. The filter coefficients, interpolation values and prefix weights are rational, computable by exact polynomial arithmetic. The high-bit amplitudes involve square roots of dyadics, so this specifies a real-arithmetic mixture without presuming exact sampling of arbitrary irrational weights. Finite-precision weights can be rounded with extra error allowance: approximate the signed distribution in total variation to order $`\epsilon/\lambda`$ and the scale to order $`\epsilon`$, then split the remaining error budget between rounding and sampling. The sample complexity's exponential factor means that listing every sample is not necessarily polynomial work.

For failure probability $`0\lt \delta\lt 1`$, average $`N`$ independent samples. Tropp's [matrix Hoeffding inequality](https://doi.org/10.1007/s10208-011-9099-z) applied to both signs with centered sample norm at most $`2\lambda`$ yields

```math
\Pr[\|B_N-A^{\mathrm{low}}\|>u]\le2d\exp\left(-\frac{Nu^2}{32\lambda^2}\right).
```

For the ideal mixture take $`u=\epsilon/2`$ and $`N\ge128\lambda^2\epsilon^{-2}\log(2d/\delta)`$. Together with the deterministic error this achieves error at most $`\epsilon`$ with probability at least $`1-\delta`$. Duplicate strings may be combined, giving at most

```math
O\left(m^2(m+\log(1/\delta))\exp(O(m/K))\right)
```

nonzero terms of locality $`O(K)`$ at the fixed target error.

## Consequences and limits

At $`K=\lceil\sqrt m\rceil`$, this gives $`\exp(O(\sqrt m))`$ terms, matching the obstruction in the exponent. At scale $`K=m/\log m`$, the exponential factor becomes polynomial; conversely any fixed-power polynomial term count forces $`\Omega(m/\log m)`$ locality. These bounds concern the same weighted operator at the same fixed normalized error.

The Boolean degree-weight phenomenon is prior work; the spin-specific contribution is the central-edge reduction and monotone weighted-ladder coefficient mixture. The full finite-budget frontier with sharp constants, optimized orderings, padded dimensions and simultaneous phase-optimized transverse-axis sparsity-locality are not claimed. The latter is different from [joint generator locality](joint-gauge.md). Neither resource by itself establishes optimal physical circuit cost.

[References](../references/RELATED_WORK.md)

