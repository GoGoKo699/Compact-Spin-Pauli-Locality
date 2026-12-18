# Approximate interaction locality of one transverse generator

[Repository overview](../README.md) · [Joint generator locality](joint-gauge.md)

## Model and result

Let the spin irrep have dimension $`d=2^m`$, with spin $`S=(d-1)/2`$ and ordered magnetic levels $`0,\ldots,d-1`$. Work with the normalized Hermitian generator $`A_x=2S_x/d`$. Its only nonzero matrix elements are

```math
\langle t|A_x|t-1\rangle
=\langle t-1|A_x|t\rangle
=f(t/d),\qquad
f(u)=\sqrt{u(1-u)},\qquad 1\le t\lt d.
```

The norm of $`A_x`$ is $`(d-1)/d`$. Fix an operator-norm error $`0\lt \epsilon\le 1/64`$. Interaction locality means the maximum weight of a Pauli string in a Hermitian sum which approximates this generator to error $`\epsilon`$. There is no restriction on the number of terms in this definition. The encoding uses exactly $`m`$ qubits and no unused or ancillary states.

**Theorem.** The ordinary binary encoding requires interaction locality $`m`$. Ordinary reflected Gray encoding has minimum interaction locality $`\Theta_\epsilon(\sqrt m)`$. These are claims about Pauli interaction weight at fixed normalized operator error, not about circuit depth, Pauli sparsity, or the cost of changing encodings.

### Binary obstruction

The central ladder edge $`t=d/2`$ connects binary labels $`01\cdots1`$ and $`10\cdots0`$, which differ in all $`m`$ bits. Its matrix element is $`1/2`$. No Pauli string of weight less than $`m`$ connects those two labels. The corresponding entry in every sum of such strings is therefore zero, implying operator error at least $`1/2`$. This proves the binary claim.

## Reflected Gray ladder

Index bits from least significant to most significant. If the binary bits of a label are $`b_j`$, define Gray bits $`g_j=b_j\oplus b_{j+1}`$ with $`b_m=0`$. The inverse is

```math
b_j=g_j\oplus g_{j+1}\oplus\cdots\oplus g_{m-1}.
```

For edge $`t-1\leftrightarrow t`$, write $`h=1+v_2(t)`$, the index of the carry in the binary increment. Exactly the Gray bit $`h-1`$ flips. For each Gray label define the diagonal selector

```math
P_1(g)=1,\qquad
P_h(g)=
g_{h-2}\prod_{j=0}^{h-3}(1-g_j),\qquad 2\le h\le m.
```

The empty product is one. For $`h\ge2`$, this selects the first one among the lower Gray bits at index $`h-2`$. These selectors identify precisely the endpoints of the edges carrying mask $`h`$: below the flipped bit, the Gray bits of both binary carry patterns are zero except for bit $`h-2`$, which is one. Conversely any word with that lower Gray pattern is one of the two endpoints. The selectors for $`h\ge2`$ are mutually disjoint; $`P_1`$ selects the odd-indexed ladder edges and hence is one everywhere.

The edge rank fraction depends on its unflipped upper binary bits:

```math
u_h(g)=\frac{2^{h-1}+\sum_{j=h}^{m-1}2^j b_j}{d},
\qquad f_h(g)=f(u_h(g)).
```

Both $`P_h`$ and $`f_h`$ are independent of the flipped Gray bit $`h-1`$. Writing a function of the bits as a computational-basis diagonal operator, the exact generator is

```math
A_x=\sum_{h=1}^m X_{h-1}P_h f_h.
```

Every term is Hermitian. The formula gives an ordinary weighted path: from any row there is the $`h=1`$ edge and at most one additional $`h\ge2`$ edge.

### Lower bound: one isolated edge

Only the central edge flips Gray bit $`m-1`$. Look at the matrix entry with that bit flipped and all other input bits fixed. As a function of the remaining $`m-1`$ bits, this entry of $`A_x`$ is $`1/2`$ times a single-assignment indicator.

If a Pauli string contributes to this entry, it must have an $`X`$ or $`Y`$ on bit $`m-1`$ and only $`I`$ or $`Z`$ on the other bits. Set the initial flipped bit to zero. The entry of any Pauli sum of locality $`k\ge1`$ is then a polynomial of degree at most $`k-1`$ in the remaining Boolean bits (possibly complex-valued). Taking the real part cannot increase degree or error from the real target. Operator-norm error $`\epsilon`$ bounds every entry error by $`\epsilon`$.

Rescale by two and complement selected bits. This gives a polynomial of degree at most $`k-1`$ approximating AND on $`m-1`$ bits with uniform error $`2\epsilon\lt 1/3`$. The fixed-error approximate degree of AND is $`\Omega(\sqrt m)`$ [Paturi, STOC 1992](https://doi.org/10.1145/129712.129758). Therefore the Gray interaction locality is at least $`\Omega(\sqrt m)`$. For $`m=1`$, the generator is a single Pauli rotation axis and the conclusion is immediate.

## Upper bound: a jointly monotone polynomial filter

Approximating each $`P_h`$ separately to constant error would be insufficient: summing errors over the possible bit flips could cause the total error to grow with $`m`$. We instead approximate all selectors together using one decreasing polynomial.

**Filter lemma.** For $`m\ge2`$ and $`0\lt \eta\le1/2`$, there exists a real polynomial $`p(s)`$ of degree $`O(\sqrt m\log(1/\eta))`$ such that on integer inputs $`0,1,\ldots,m`$,

```math
p(0)=1,\qquad p(1)\le\eta,\qquad
1\ge p(s)\ge p(s+1)\ge0\quad (0\le s\lt m).
```

To construct it, let $`T_r`$ denote the degree-$`r`$ Chebyshev polynomial satisfying $`T_r(\cos\theta)=\cos(r\theta)`$. For a threshold $`a=2^j\le m/2`$, define

```math
q_a(x)=\frac{T_{r_a}((m+a-2x)/(m-a))}
{T_{r_a}((m+a)/(m-a))}.
```

The scaled argument belongs to $`[-1,1]`$ when $`a\le x\le m`$. For $`0\le x\le a`$ it lies between one and the denominator's argument. Consequently $`q_a(0)=1`$, $`|q_a(x)|\le1`$ throughout $`[0,m]`$, and $`|q_a(x)|\le 1/T_{r_a}((m+a)/(m-a))`$ for $`x\ge a`$.

The denominator is a hyperbolic cosine. In particular,

```math
\alpha_a=\mathrm{arcosh}\left(\frac{m+a}{m-a}\right)
=2\mathrm{artanh}\sqrt{a/m}\ge2\sqrt{a/m},
\qquad T_r\left(\frac{m+a}{m-a}\right)=\cosh(r\alpha_a).
```

Choose $`r_1=\lceil\mathrm{arcosh}(32/\sqrt\eta)/\alpha_1\rceil`$ so that the threshold-one factor has magnitude at most $`\sqrt\eta/32`$ for $`x\ge1`$. For other thresholds choose $`r_a=\lceil\mathrm{arcosh}(4)/\alpha_a\rceil`$ so their magnitudes are at most $`1/4`$ beyond their thresholds. Form their product $`q(x)=\prod_{a=2^j\le m/2}q_a(x)`$.

The degree is $`O(\sqrt m\log(1/\eta))`$, since the remaining degree bounds form a geometric sum (and the number of rounding terms is $`O(\log m)`$). At any integer $`1\le x\le m`$, all thresholds up to $`x`$ contribute their small bounds. If $`J=\min(\lfloor\log_2(m/2)\rfloor,\lfloor\log_2 x\rfloor)`$, then

```math
|q(x)|\le\frac{\sqrt\eta}{32}4^{-J}
\le\frac{\sqrt\eta}{2x^2},
\qquad
\sum_{x=1}^m q(x)^2\le\frac{\eta}{4}\sum_{x=1}^{\infty}x^{-4}<\eta.
```

Here $`2^J>x/4`$ whether the smaller threshold limit is $`x`$ or $`m/2`$. Also $`q(0)=1`$. Define on integer arguments

```math
p(s)=\frac{\sum_{x=s}^{m}q(x)^2}{\sum_{x=0}^{m}q(x)^2}.
```

This is the restriction of a polynomial of degree at most $`2\deg q+1`$: any polynomial $`q(x)^2`$ has a polynomial discrete antiderivative $`Q(x)`$ satisfying $`Q(x+1)-Q(x)=q(x)^2`$ (expand in the binomial-polynomial basis and use its finite-difference identity). The numerator is $`Q(m+1)-Q(s)`$. Nonnegativity, monotonicity on integers, $`p(0)=1`$, and $`p(1)\le\eta`$ follow directly. This proves the lemma; monotonicity between integers is neither required nor asserted.

### Simultaneously approximating the selectors

Let $`s_l=\sum_{j=0}^{l-1}g_j`$ be the number of ones in the first $`l`$ Gray bits, with $`s_0=0`$. Use the exact first selector and the filtered differences

```math
\widetilde P_1=1,\qquad
\widetilde P_h=p(s_{h-2})-p(s_{h-1}),\qquad h\ge2.
```

Each $`\widetilde P_h\ge0`$ on bit strings and has Boolean degree at most $`\deg p`$. They do not depend on the flipped bit. If there is a first one among bits $`0,\ldots,m-2`$, the corresponding nontrivial selector has filtered mass $`1-p(1)`$, and the later filtered mass telescopes to at most $`p(1)`$. If there is no such one, all nontrivial selectors and their filtered values are zero. Thus at every label,

```math
\sum_{h=1}^m|P_h-\widetilde P_h|\le2\eta,
\qquad
\sum_{h=1}^m\widetilde P_h\le2.
```

The bound does not grow with the number of selectors.

### Approximating the edge magnitudes

For integer $`K\ge1`$, keep only the $`K`$ highest binary bits when evaluating the sum in $`u_h`$; keep the carry constant exactly:

```math
\bar u_h=\frac{2^{h-1}+\sum_{j=\max(h,m-K)}^{m-1}2^j b_j}{d},
\qquad \bar f_h=f(\bar u_h).
```

If $`K\ge m`$ no bits are omitted. Otherwise $`|\bar u_h-u_h|\lt 2^{-K}`$. Since

```math
|f(u)-f(v)|\le\sqrt{|u(1-u)-v(1-v)|}\le\sqrt{|u-v|}
```

for $`u,v\in[0,1]`$, we have $`|\bar f_h-f_h|\le2^{-K/2}`$ uniformly. The approximate magnitude only uses high binary bits, each obtainable from the highest $`K`$ Gray bits. It is therefore a real function of at most $`K`$ Gray bits, has a Boolean/Walsh polynomial representation of degree at most $`K`$, and is independent of the flipped bit.

### The approximating Pauli sum

Set

```math
\widetilde A_x=\sum_{h=1}^{m} X_{h-1}\widetilde P_h\bar f_h.
```

Every term is Hermitian because its diagonal factor does not depend on its flipped bit. Each diagonal factor has degree at most $`\deg p+K`$ in Boolean bits; converting $`g_i=(I-Z_i)/2`$ into Pauli factors does not increase degree. The interaction locality is at most $`1+\deg p+K`$.

An absolute row sum of the difference is bounded by the sum of the individual absolute edge errors in that row. Since $`f_h\le1/2`$,

```math
\begin{aligned}
\sum_h|P_h f_h-\widetilde P_h\bar f_h|
&\le \frac12\sum_h|P_h-\widetilde P_h|
 +2^{-K/2}\sum_h\widetilde P_h\\
&\le\eta+2\,2^{-K/2}.
\end{aligned}
```

The difference is Hermitian, whose operator norm is bounded by its largest absolute row sum. Taking $`\eta=\epsilon/2`$ and $`K=\lceil 2\log_2(4/\epsilon)\rceil`$ proves

```math
\|A_x-\widetilde A_x\|\le\epsilon,\qquad
\mathrm{locality}(\widetilde A_x)\le
1+O(\sqrt m\log(1/\epsilon))+O(\log(1/\epsilon)).
```

For fixed $`\epsilon`$ this is $`O(\sqrt m)`$, matching the isolated-edge lower bound. The proof provides an explicit coefficient-generation method (via polynomial expansion) but does not assert that all nonzero coefficients can be listed in polynomial time or that circuit synthesis uses this interaction weight as its gate complexity.

The result treats one transverse generator in the ordinary Gray phase convention. Simultaneous approximation of the other transverse generator is a separate question; see [joint generator locality](joint-gauge.md).
