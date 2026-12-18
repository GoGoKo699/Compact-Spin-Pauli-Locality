# From quantum Fourier analysis to a compact spin

## The educational anchor and reading route

Ashley Montanaro and Tobias J. Osborne, **Quantum boolean functions**, *Chicago Journal of Theoretical Computer Science* 2010, no. 1, [arXiv:0810.2435v5](https://arxiv.org/abs/0810.2435v5) ([PDF, version 5](https://arxiv.org/pdf/0810.2435v5), 24 August 2010).

Read these parts rather than the complete paper.

| Source | What to take from it | What this project adds |
|---|---|---|
| §2, eqs. (5)–(7) | Operators as a Hilbert space; normalized inner product and Schatten norms | Worst-input spectral error for spin generators, rather than normalized mean-square error |
| §5, eqs. (19)–(22) | Tensor products of Pauli matrices give an orthonormal operator basis; coefficients of a Hermitian operator are real | A spin-specific grouping by bit-flip masks |
| §5, Props. 9–10 and eqs. (26)–(28) | The diagonal/classical Fourier specialization, Parseval identity and Pauli degree | Off-diagonal slices with Boolean polynomial degree, exact support and robust locality |
| §7.3, Defs. 37–38 | The larger context of Hamiltonian dynamics, operator approximation and local systems | Pauli support size as a resource, not a geometrical-distance or learning-query claim |

Sections 2 and 5 are the core reading. Section 7.3 can be read as context; its dynamics-learning theorem is not used here. The source defines a quantum Boolean function as an involutory unitary. Spin generators generally are not involutions. The Pauli expansion and Fourier-degree machinery in §5 applies to arbitrary operators, so this distinction does not prevent its use here. We do not invoke the source's Boolean-function-specific structural theorems for spin.

## Translation of notation

| Object | Anchor notation | Here |
|---|---|---|
| Number of qubits | $`n`$ | $`m`$ |
| Operator dimension | $`2^n`$ | $`d=2^m=2S+1`$ |
| Pauli string | $`\sigma^s`$ or $`\chi_s`$ | $`P`$, or $`P(v,w)=i^{\lvert v\cap w\rvert}X^v Z^w`$ |
| Coefficient of an operator | $`\widehat f_s=2^{-n}\mathrm{Tr}((\sigma^s)^\dagger f)`$ | $`a_P=d^{-1}\mathrm{Tr}(P A)`$ |
| Degree | Largest weight of a nonzero Pauli coefficient | Pauli locality $`k`$, the largest number of nonidentity factors in a retained term |

The Pauli weight is the size of the support of one string. The number of strings counts how many coefficients are nonzero. The union of the supports can be the whole register even when every string has small weight. The project's error criterion is the spectral norm $`\lVert A-B\rVert_\infty`$; a small normalized Hilbert–Schmidt error in the anchor does not by itself imply small spectral error for growing dimension.

## Start with a four-level spin

Let $`S=3/2`$, $`d=4`$. Label the spin ladder by $`t=0,1,2,3`$ in order of increasing magnetic quantum number. The diagonal generator is $`A_z=2S_z/d`$. The normalized $`A_x=2S_x/d`$ connects adjacent levels with matrix entries

```math
\langle t|A_x|t-1\rangle=\frac{\sqrt{t(d-t)}}{d},\qquad t=1,2,3.
```

The entries are $`\sqrt{3}/4`$, $`1/2`$, $`\sqrt{3}/4`$. They are dimensionless because the generator is normalized by $`d`$.

| Ladder level | Binary label | Reflected Gray label |
|---|---|---|
| 0 | 00 | 00 |
| 1 | 01 | 01 |
| 2 | 10 | 11 |
| 3 | 11 | 10 |

In two-bit binary order, the endpoint labels of the middle transition differ in both bits. With the most significant bit on the left, the exact expansion is

```math
A_x^{\mathrm{bin}}=\frac{\sqrt{3}}4 I\otimes X
   +\frac14(X\otimes X+Y\otimes Y).
```

The first term supplies the outside transitions. $`X\otimes X+Y\otimes Y`$ exchanges 01 with 10 with amplitude 2 but cancels the unwanted 00–11 transition. Any one-local operator has zero matrix element between 01 and 10, so a one-local approximation incurs spectral error at least $`1/2`$.

In Gray order, every adjacent level differs in only one bit. The two middle levels have labels 01 and 11. The outside transitions still come from $`I\otimes X`$, but the middle one flips the high bit only when the low bit is 1. Consequently

```math
A_x^{\mathrm{Gray}}=\frac{\sqrt{3}}4 I\otimes X
  +\frac14 X\otimes I-\frac14 X\otimes Z .
```

Both have three Pauli terms. Both contain a weight-two term: Gray ordering removes the two-bit transition, not its conditional dependence. This finite example illustrates why exact count and Pauli weight must be treated separately. Larger ladders expose their asymptotic differences. See the [exact-count proof](../science/exact-count.md).

## A weighted transition is a Boolean function on the remaining bits

To generalize the four-level example, write a Pauli string using two binary masks $`v,w`$. Here $`v`$ indicates sites where a string flips the computational bit and $`w`$ indicates its sign mask (including sites that carry a $`Y`$ rather than $`X`$). For input label $`b`$,

```math
P(v,w)|b\rangle=i^{\lvert v\cap w\rvert}(-1)^{w\cdot b}|b\oplus v\rangle.
```

The weight is $`|v\cup w|`$. With $`v`$ fixed, the coefficient function of the transition $`b\longmapsto b\oplus v`$ is a Fourier polynomial in the bits of $`b`$. Its basis consists of parity characters. This extends the diagonal case in §5, Proposition 9: the same Fourier analysis applies to any one fixed displacement slice, not just the diagonal. For a single-bit displacement, fixing the input value of that bit leaves a polynomial of degree at most $`k-1`$ when the operator is $`k`$-local.

Each matrix entry of an error operator is no larger in magnitude than its spectral norm. Hence a small operator-norm error implies a uniform pointwise approximation of every slice. Conversely, for a Hermitian matrix error, the maximum absolute row sum upper-bounds the spectral norm. This is how Boolean approximation becomes a statement about the complete spin operator. See [the model and norm conventions](../science/model.md) and [approximate locality](../science/approximate-locality.md).

## Exact coefficients and approximate degree

The spin weights are not generic independent real numbers; their square-root structure is crucial. The exact proof exploits the unique rational central edge and independence of distinct irrational squarefree radicals. It then exploits binary carry masks and the even Fourier spectrum of the remaining amplitude to obtain the full-width binary/Gray count. These are project-specific proofs, not consequences of the anchor's Boolean-function theorems.

In standard reflected Gray order, the masks become single-bit flips. The corresponding conditional transitions are selected by prefix tests, which may still depend on many bits. The lone central-edge slice is a one-assignment indicator. Uniform polynomial approximation of that indicator is the classical approximate-degree problem for AND (up to relabeling). The project uses the AND lower bound as an imported theorem, together with a row-sum construction that approximates every prefix selector jointly. The monotone approximants ensure that errors do not accumulate linearly over the many different masks. Truncating the weight function to its most significant rank digits controls the remaining amplitude error.

These extra steps produce a matched square-root-in-$`m`$ locality scaling for standard reflected Gray $`A_x`$ at fixed small spectral error. The lower bound is not a worst-encoding classification. See [approximate locality](../science/approximate-locality.md) for the actual constants, hypotheses and construction.

## Both transverse axes: the phase problem

The companion operator $`A_y`$ has an orientation sign in its imaginary matrix entries. Even when $`A_x`$ has low approximate degree, the Gray ordering can introduce a parity involving nearly all higher bits into $`A_y`$. The two Hermitian transverse operators combine as $`R=A_x+iA_y`$, the normalized raising operator, whose directed transition magnitudes do not depend on the choice of basis phases.

If both axes were simultaneously very low-locality, the approximated complex slice would have low degree. Squaring its magnitude at most doubles that degree. However, a phase-invariant slice of the true raising operator has a nonzero high-bit full-parity coefficient in its squared magnitude. Pointwise approximation controls the error in this coefficient, giving the joint lower bound. In the other direction, one can choose signs along the path of levels so that each transverse axis carries roughly half of the orientation parity. Since a path has no cycles, recursive phase assignment is consistent. Approximate the remaining magnitudes using the single-axis construction. The resulting joint upper and lower laws match in their leading $`m/2`$ scale for fixed small error, with $`A_z`$ accommodated by truncating its most significant rank digits.

The gauge optimization is over phases of a fixed reflected Gray ordering, not arbitrary changes of computational basis. See [joint gauge](../science/joint-gauge.md).

## Sparse is not the same as local

The sum of absolute Pauli coefficients is a useful resource distinct from both support count and degree. The exact coefficient grouping in binary and Gray gives an $`O(m)`$ bound despite exponentially many exact nonzero terms. A finite Taylor approximation to the smooth amplitude weights admits a classical signed-Pauli sampler without enumerating every coefficient. Matrix concentration then bounds the spectral error of the empirical mean using a polynomial number of terms.

This is how an exponentially large exact expansion can have a polynomial-size approximation. The sampling construction and its concentration proof are supplied in [sparse approximation](../science/sparse-approximation.md), not in the anchor. The resulting Pauli terms need not have the small degree of the different locality construction. There is a sharp obstruction to achieving both improvements at once in ordinary reflected Gray order.

## The joint locality–sparsity law

Keep the ordinary Gray phase convention, fix a small normalized error and suppose one approximation to the X generator has locality $`k`$ and at most $`P`$ Pauli terms. The central flip slice from the locality proof is again a uniform approximation to a one-assignment indicator. Now it inherits two restrictions: degree at most $`k-1`$ and at most $`P`$ Fourier characters.

The extra support restriction strengthens the degree argument. One can restrict some bits to the distinguished assignment, leaving a smaller AND problem. The restricted Fourier characters have supports drawn from the original limited list. A carefully chosen restriction keeps sufficiently many variables while making all surviving characters low-degree. The approximate-degree lower bound for that smaller AND then yields

```math
(k-1)\log(P+1)=\Omega(m).
```

For locality on its optimal square-root scale, the logarithm of the required number of terms is at least a constant times the square root of the register size. The matching construction combines the low-degree approximation with a coefficient-mass bound from interpolation and sampling that retains that degree. Thus a polynomial term count and locality on its optimal square-root scale cannot both be realized in one ordinary Gray X approximation at the stated error.

The precise constants, regimes and proof are in [joint resources](../science/joint-resources.md). This joint-resource statement is about one axis in the ordinary Gray labeling and phase choice, not the separately gauge-optimized all-axis task. No result here turns Pauli count directly into optimal gate depth.

## Continue

The [30-milestone map](milestones.md) places these components into a dependency-ordered scientific story. The [learning route](README.md) links the direct proofs.
