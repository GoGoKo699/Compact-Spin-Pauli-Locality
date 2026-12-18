# Compact spin Pauli locality

**How much Pauli locality and sparsity can a fully compact representation of a large spin retain?**

Encode the spin $`S=(2^m-1)/2`$ on exactly $`m`$ qubits, with no unused states, and normalize the spin generators by $`A_j=2S_j/2^m`$. Exact Pauli expansions, low-weight approximations, and sparse approximations measure three distinct resources.

## Main results

- **Exact obstruction.** Under every real signed permutation of the magnetic basis, each transverse generator requires at least $`2^{m-1}`$ Pauli terms and has a term of weight $`m`$. For ordinary binary and reflected Gray encodings, the exact transverse count is $`L=(m+1)2^{m-2}`$ per axis, with $`m`$ longitudinal terms. The exact two-spin isotropic interaction has $`2L^2+m^2=\Theta(S^2\log^2 S)`$ nonzero terms on this full-width subsequence.
- **Approximate locality.** At fixed small operator-norm error (for example $`1/64`$), ordinary binary $`A_x`$ still needs weight $`m`$; ordinary reflected Gray $`A_x`$ needs only $`\Theta(\sqrt m)`$. Ordinary Gray $`A_y`$ still needs weight $`m`$.
- **Phase optimization.** For fixed reflected Gray labels and arbitrary ladder phases, simultaneous approximation of both transverse axes requires maximum weight at least $`1+\lceil(m-1)/2\rceil`$. An explicit real-sign choice achieves $`m/2+O(\sqrt m)`$.
- **Approximate sparsity.** Ordinary binary and Gray admit polynomial-size approximate Pauli representations at fixed normalized error, constructible by sampling without expanding the exponential exact sum.
- **Joint locality–sparsity tradeoff.** For ordinary Gray $`A_x`$, locality $`k`$ and the number $`P`$ of Pauli terms must satisfy $`(k-1)\log(P+1)=\Omega(m)`$. Matching tradeoffs up to constants in locality and the exponent, with a polynomial prefactor in term count, yield exponentially many terms in $`\sqrt m`$ at optimal-scale locality and locality of order $`m/\log m`$ at polynomial sparsity.

These statements concern normalized operator approximation in the specified encodings, not optimal native circuit complexity or lower bounds over all changes of basis. The error at unnormalized physical evolution times scales differently.

## Reading and learning

- [Scientific account](science/README.md) — model, theorems, proofs and resource distinctions.
- [Learning path](learning/README.md) — educational source bridge and 30 milestones.
- [Related work](references/RELATED_WORK.md) — prior results, context and scope.
- [Finite verification](verification/README.md) — exact and numerical consistency checks.

## Reproduce

```bash
python -m pip install -r verification/requirements.txt
python verification/check_spin.py
```

The checks corroborate finite instances and implementations; the asymptotic statements rely on the analytic proofs.

## Purpose and contact

This repository serves as a record of the work and a guide for the author’s self-directed learning. For discussion or potential collaboration, please contact Ruge Lin at [gogoko699@gmail.com](mailto:gogoko699@gmail.com).
