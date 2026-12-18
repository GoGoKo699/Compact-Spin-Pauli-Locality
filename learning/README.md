# Learning the compact-spin locality results

A spin of magnitude $`S=3/2`$ has four magnetic levels. Two qubits can represent all four, but choosing how to label them changes which Pauli strings realize its transverse spin operators. Pauli term count and the number of qubits touched by a single term are different costs. Neither is automatically the cost of a compiled circuit.

The single educational anchor is **Ashley Montanaro and Tobias J. Osborne, _Quantum boolean functions_**, *Chicago Journal of Theoretical Computer Science* 2010, no. 1. Use [arXiv:0810.2435v5](https://arxiv.org/abs/0810.2435v5), dated 24 August 2010.

- Section 2 develops the operator-space inner product and Schatten norms.
- Section 5 explains the Pauli Fourier basis, the classical diagonal specialization, coefficient weights and Fourier degree.
- Section 7.3 gives context for locality of quantum dynamics; its geometrical locality and learning task differ from the Pauli representation question studied here.

Start with [the source bridge](bridge.md), including the four-level example. It translates the source's Fourier notation to a weighted spin ladder, and explains the additional ingredients needed for the exact, approximate, and joint-axis results. The spin generators themselves are not quantum Boolean functions: the source's expansion applies to arbitrary operators.

The [30-milestone map](milestones.md) has two connected phases: 12 background/preliminaries milestones to build a common representation and resource model, and 18 narrative/innovation milestones to assemble the exact-count, locality and joint-resource results with their limitations. This is a project-understanding map, not a list of every technical lemma.

## Read the results

| Question | Scientific account |
|---|---|
| What is the spin, encoding, target error and resource being measured? | [Model](../science/model.md) |
| Why can the exact number of Pauli terms grow exponentially? | [Exact count](../science/exact-count.md) |
| Why does the reflected Gray encoding improve approximation of one transverse axis? | [Approximate locality](../science/approximate-locality.md) |
| Why is jointly approximating both transverse axes harder, and what can a phase gauge change? | [Joint gauge](../science/joint-gauge.md) |
| How can a randomized sparse approximation avoid enumerating exponentially many exact terms? | [Sparse approximation](../science/sparse-approximation.md) |
| What is the price of retaining optimal Gray locality while also minimizing Pauli term count? | [Joint resources](../science/joint-resources.md) |

The results concern the full spin representation $`2S+1=2^m`$, without padding or ancillas, and approximation of normalized generators in spectral norm. Exact real-phase signed-permutation statements, single-axis reflected Gray statements, and joint statements for arbitrary phases in that fixed Gray order have different scopes. The sparse approximation is a separate representation guarantee. The joint locality–sparsity theorem for the ordinary Gray X axis explains why retaining its optimal-scale locality instead requires exponentially many terms in the square root of the register size.
