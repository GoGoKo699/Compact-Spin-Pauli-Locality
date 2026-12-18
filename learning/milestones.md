# The 30-milestone map

The project first combines angular momentum, bit encodings, Pauli Fourier analysis and error norms (12 background/preliminaries milestones). Its narrative then uses that shared framework to derive exact-count, robust-locality, phase-gauge and approximation-resource laws (18 narrative/innovation milestones). The map covers the scientific story as a whole, not every technical lemma. Each milestone points to an understanding target and its prerequisites.

The educational source is Montanaro and Osborne, *Quantum boolean functions*, [arXiv:0810.2435v5](https://arxiv.org/abs/0810.2435v5). The [source bridge](bridge.md) supplies the spin-specific steps that the source does not cover. Section references to the anchor below are to that version.

## Phase I — Background and preliminaries (M01–M12)

### M01 — A spin as a finite quantum system
- **Central question:** What does a spin magnitude say about the dimension and magnetic levels of its state space?
- **Understanding target:** Relate spin magnitude, the number of levels and the smallest full-width qubit register.
- **Dependencies and story role:** None; establishes the physical object and the full-width setting.
- **Conceptual connection:** A higher spin needs more than two magnetic states, but one can encode all of them into a register.
- **Sources:** [Model](../science/model.md); [four-level example](bridge.md#start-with-a-four-level-spin).

### M02 — The weighted spin ladder
- **Central question:** Why do transverse spin operators connect neighboring magnetic levels rather than all pairs?
- **Understanding target:** Explain the diagonal and adjacent-level actions of the normalized spin generators, and identify the central edge as the largest transverse entry.
- **Dependencies and story role:** M01; replaces the dimension count with the actual operators.
- **Conceptual connection:** A weighted path captures the off-diagonal data, while the longitudinal axis assigns a value to each vertex.
- **Sources:** [Model](../science/model.md); [four-level example](bridge.md#start-with-a-four-level-spin).

### M03 — A basis encoding is more than a dimension count
- **Central question:** Which features of a spin change when its ladder states are relabeled and rephased?
- **Understanding target:** Distinguish computational-basis permutations, real sign gauges and arbitrary phase gauges from general changes of basis; explain invariance of the physical spin spectrum.
- **Dependencies and story role:** M01–M02; defines the allowed encoding choices.
- **Conceptual connection:** Equivalent spin operators can differ in the resources of their representation on physical qubits.
- **Sources:** [Model](../science/model.md); [joint gauge](../science/joint-gauge.md).

### M04 — Local Pauli actions
- **Central question:** What do identity, X, Y and Z do to computational states, and how do their tensor products act?
- **Understanding target:** Identify flips, signs and phases of a Pauli string and the sites on which it acts nontrivially.
- **Dependencies and story role:** M03; supplies the basic operator language.
- **Conceptual connection:** The spin ladder's allowed transitions can be compared directly with patterns of qubit flips.
- **Sources:** Anchor §5, eq. (19); [model](../science/model.md).

### M05 — Expansion in an orthonormal operator basis
- **Central question:** How can one extract a unique coefficient for every Pauli string?
- **Understanding target:** Use normalized Hilbert–Schmidt orthogonality and the trace coefficient formula; recognize why Hermiticity gives real coefficients.
- **Dependencies and story role:** M04; turns individual Pauli actions into a complete representation.
- **Conceptual connection:** We can count exact support without ambiguity from a chosen algebraic expression.
- **Sources:** Anchor §2 and §5, eqs. (20)–(22), Prop. 10; [model](../science/model.md).

### M06 — Bit-flip masks and transition slices
- **Central question:** Which Pauli terms can contribute to an entry between two encoded spin states?
- **Understanding target:** Determine the fixed XOR mask of a displacement, and understand how sign masks decorate that displacement without changing which bits flip.
- **Dependencies and story role:** M03–M05; isolates a specific matrix slice from the complete expansion.
- **Conceptual connection:** For each displacement, the coefficient of a transition is a parity polynomial on the bits.
- **Sources:** Anchor §5; [transition bridge](bridge.md#a-weighted-transition-is-a-boolean-function-on-the-remaining-bits); [model](../science/model.md).

### M07 — Classical Fourier functions inside a quantum operator
- **Central question:** Why do diagonal functions and individual transition slices reduce to functions on bit strings?
- **Understanding target:** Relate Z characters to Boolean parities, interpret Walsh degree and explain how conditioning on one flipped bit reduces the remaining polynomial-degree budget.
- **Dependencies and story role:** M05–M06; connects qubit operators to classical polynomial approximation.
- **Conceptual connection:** A Boolean condition on which edge exists can generate high Pauli degree even when only a single bit flips.
- **Sources:** Anchor §5, Prop. 9 and eqs. (26)–(28); [transition bridge](bridge.md#a-weighted-transition-is-a-boolean-function-on-the-remaining-bits).

### M08 — Three representation resources
- **Central question:** Why are Pauli term count, Pauli one-norm and maximum Pauli weight different?
- **Understanding target:** Distinguish number of nonzero coefficients, sum of their absolute values and largest support size; distinguish locality from union-of-support and geometrical locality.
- **Dependencies and story role:** M04–M07; names the independent resources to be optimized.
- **Conceptual connection:** A dense sum of low-weight terms and a sparse sum of high-weight terms can describe very different physical demands.
- **Sources:** Anchor §5, eqs. (26)–(28), §7.3 for contrast; [model](../science/model.md).

### M09 — Uniform error versus mean-square coefficient error
- **Central question:** How strong is a guarantee in operator norm?
- **Understanding target:** Explain why any matrix entry of the error is bounded by operator norm, why row sums upper-bound the norm of a Hermitian error, and why normalized Hilbert–Schmidt closeness alone is insufficient.
- **Dependencies and story role:** M05–M08; chooses the approximation standard.
- **Conceptual connection:** The criterion transfers between the matrix, Fourier and physical input-state viewpoints.
- **Sources:** Anchor §2; [model](../science/model.md); [transition bridge](bridge.md#a-weighted-transition-is-a-boolean-function-on-the-remaining-bits).

### M10 — Binary and reflected Gray labeling
- **Central question:** How does a binary carry become a single-bit Gray transition?
- **Understanding target:** Relate ladder order to the XOR masks and inverse Gray transformation; recognize a CNOT basis change as a permutation of Pauli strings, not necessarily their weights.
- **Dependencies and story role:** M02–M03, M06; compares natural encodings at fixed register size.
- **Conceptual connection:** Both encodings represent the same spin but distribute conditional transitions differently.
- **Sources:** [Model](../science/model.md); [four-level example](bridge.md#start-with-a-four-level-spin); [exact count](../science/exact-count.md).

### M11 — Orientation and Hermiticity of a transition
- **Central question:** Why do the two transverse operators share transition magnitudes but differ in signs and phases?
- **Understanding target:** Separate a symmetric real edge from an antisymmetric imaginary edge and relate their directed combination to the raising operator.
- **Dependencies and story role:** M02, M04, M06, M10; sets up the noncommuting-axis comparison.
- **Conceptual connection:** An encoding that simplifies magnitude conditions may leave a difficult orientation phase.
- **Sources:** [Model](../science/model.md); [joint gauge](../science/joint-gauge.md).

### M12 — Assemble the approximation task
- **Central question:** What precisely should a resource-efficient encoded spin Hamiltonian reproduce?
- **Understanding target:** Integrate full-width encoding, normalized generators, spectral error, Pauli count and locality; distinguish the result's fixed normalized time scale from unscaled physical time and a compiled gate cost.
- **Dependencies and story role:** M01–M11; completes the preliminaries by stating the model and resource questions together.
- **Conceptual connection:** The same encoding can now be evaluated by exact cost, approximate locality, phase compatibility and sparse representations under a common error standard.
- **Sources:** [Model](../science/model.md); [learning route](README.md).

## Phase II — Narrative and innovation (M13–M30)

### M13 — An exceptional rational ladder edge
- **Central question:** Why does the central edge have a special arithmetic role?
- **Understanding target:** Recognize the factorization of a ladder weight into powers of two and odd coprime factors; explain why only the central nonzero weight is rational.
- **Dependencies and story role:** M02, M06; starts the exact-support proof.
- **Conceptual connection:** Other edges contain irrational squarefree radicals, so the central edge supplies an uncancellable rational contribution.
- **Sources:** [Exact count](../science/exact-count.md).

### M14 — Exact support forced by one transition
- **Central question:** Can a clever permutation or real sign choice remove all high-weight terms?
- **Understanding target:** Explain why the center's displacement and allowed parity masks force exponentially many nonzero exact coefficients, including a full-weight one, for each transverse axis under real signed permutations.
- **Dependencies and story role:** M05–M06, M11, M13; converts arithmetic into a representation obstruction.
- **Conceptual connection:** The exact obstruction survives any real signed relabeling, but not necessarily arbitrary complex phases.
- **Sources:** [Exact count](../science/exact-count.md).

### M15 — Count the terms within a binary carry class
- **Central question:** How do the carry selector and the upper-register amplitude combine to determine an exact Pauli count?
- **Understanding target:** Understand why complementary lower endpoint patterns select all even or odd Fourier masks, and why the upper square-root amplitude has full even Walsh support.
- **Dependencies and story role:** M06–M07, M10–M11, M14; builds the exact count mechanism.
- **Conceptual connection:** Each carry class factors the spin ladder into a lower logic condition and upper magnitude function.
- **Sources:** Anchor §5, Prop. 9; [exact count](../science/exact-count.md).

### M16 — From one spin to two-site exchange
- **Central question:** Why do the binary and reflected Gray exact counts agree, and how do they give an exchange term count?
- **Understanding target:** Combine carry-class contributions and disjoint axis supports; obtain the explicit full-width two-site expression and understand its scaling, scope and distinction from finite-range numerical fits.
- **Dependencies and story role:** M08, M10, M15; completes the exact-count narrative.
- **Conceptual connection:** On ordinary binary or Gray encodings the transverse counts are equal and each tensor-product axis contribution has disjoint support, giving a sum of squares rather than a count inferred from a fit.
- **Sources:** [Exact count](../science/exact-count.md).

### M17 — Binary locality remains rigid under error
- **Central question:** Does allowing a small spectral error remove the full-register binary interaction requirement?
- **Understanding target:** Use the central transition's Hamming distance and its magnitude to show a lower bound valid for every lower-locality approximant.
- **Dependencies and story role:** M06, M09–M10, M13; distinguishes stable locality from exact nonzero counts.
- **Conceptual connection:** Missing an order-one individual matrix entry is incompatible with uniform small operator error.
- **Sources:** [Approximate locality](../science/approximate-locality.md).

### M18 — The Gray isolated edge and approximate AND
- **Central question:** Why is Gray's single-bit central flip not automatically a low-degree transition?
- **Understanding target:** Understand that fixing the displaced bit leaves a one-assignment indicator, that a low-weight Pauli approximation induces a low-degree Boolean approximation, and that AND's fixed-error approximate degree gives a square-root lower bound.
- **Dependencies and story role:** M07, M09–M10, M17; proves a nontrivial robust Gray converse.
- **Conceptual connection:** The difficulty moves from flipping many bits to recognizing a condition on their values.
- **Sources:** [Approximate locality](../science/approximate-locality.md); [bridge](bridge.md#exact-coefficients-and-approximate-degree).

### M19 — Approximate all prefix selectors together
- **Central question:** Why not approximate each Gray transition condition independently?
- **Understanding target:** Explain how a decreasing polynomial on integer prefix counts yields nonnegative differences and a telescoping error bound that does not grow with the number of masks.
- **Dependencies and story role:** M07, M09, M18; constructs the core of the matching upper bound.
- **Conceptual connection:** Jointly controlled selector mass, rather than independent per-term uniform error, keeps the entire matrix accurate.
- **Sources:** [Approximate locality](../science/approximate-locality.md).

### M20 — Approximate the weights and finish the Gray bound
- **Central question:** How does an approximation of conditions and high-rank digits become an approximation in spectral norm?
- **Understanding target:** Relate truncation of rank digits to magnitude error, combine it with the telescoping selector errors and use a maximum row sum to certify the complete Hermitian approximation.
- **Dependencies and story role:** M09, M18–M19; matches the square-root-in-register-size locality law for the usual Gray transverse X axis.
- **Conceptual connection:** A bounded number of high digits suffices for the smooth spin magnitudes at fixed error; the costly part is the conditional edge selection.
- **Sources:** [Approximate locality](../science/approximate-locality.md).

### M21 — Orientation can retain high parity
- **Central question:** Why does the ordinary Gray construction for the X axis not immediately solve the Y axis?
- **Understanding target:** Identify orientation parity on the upper Gray bits and distinguish the imaginary directed transition from the real symmetric magnitude.
- **Dependencies and story role:** M11, M18–M20; motivates simultaneous phase-aware approximation.
- **Conceptual connection:** The same path and the same edge magnitudes can lead to different robust Pauli degrees.
- **Sources:** [Joint gauge](../science/joint-gauge.md).

### M22 — A joint lower bound that survives phase choices
- **Central question:** How can a proof detect a cost if arbitrary basis phases are allowed in the Gray order?
- **Understanding target:** Combine approximants into a complex raising slice, square its magnitude to cancel phase, and understand how Fourier-degree doubling and persistent full parity contradict jointly too-low locality.
- **Dependencies and story role:** M07, M09, M11, M21; makes the joint obstruction gauge-invariant.
- **Conceptual connection:** The obstruction comes from the squared magnitude of the directed ladder, not a particular assignment of imaginary signs.
- **Sources:** [Joint gauge](../science/joint-gauge.md).

### M23 — Distribute parity with a consistent gauge
- **Central question:** How can local changes of ladder phases reduce the larger of two transverse locality costs?
- **Understanding target:** Understand splitting the orientation parity into nearly equal groups, assigning consistent signs along a path, approximating their remaining common magnitudes and retaining a bounded-locality longitudinal approximation.
- **Dependencies and story role:** M03, M20–M22; closes the simultaneous-axis locality scaling at leading order.
- **Conceptual connection:** The path has no cycles to obstruct the recursive sign assignment; phase gauge redistributes, rather than eliminates, the orientation cost.
- **Sources:** [Joint gauge](../science/joint-gauge.md).

### M24 — Exponential count with a modest Pauli one-norm
- **Central question:** Why might exponentially many exact nonzero terms remain easy to sample?
- **Understanding target:** Explain how the sign pattern of the upper amplitude's Walsh coefficients and the selectors' one-norm bound yield a one-norm linear in the register size.
- **Dependencies and story role:** M08, M15–M16; prepares an approximate-count mechanism distinct from locality.
- **Conceptual connection:** Many nonzero coefficients may have small total magnitude; exact support size alone does not bound approximate support size.
- **Sources:** [Exact count](../science/exact-count.md); [sparse approximation](../science/sparse-approximation.md).

### M25 — Sample Pauli terms without listing them
- **Central question:** How can a finite signed-Pauli sampler exploit the exact spin structure?
- **Understanding target:** Trace the carry choice, lower parity-mask choice, Taylor truncation and XOR construction of a term; distinguish the sampling budget from exponential coefficient enumeration.
- **Dependencies and story role:** M06, M15, M24; supplies an explicit classical generation method.
- **Conceptual connection:** The coefficient factorization makes the approximate representation operational rather than merely a term-count existence proof.
- **Sources:** [Sparse approximation](../science/sparse-approximation.md).

### M26 — Concentration gives a uniform sparse approximation
- **Central question:** When does an empirical sum of sampled Pauli strings approximate the entire generator?
- **Understanding target:** Understand why the sampled operator has the target mean after Taylor truncation, how matrix concentration bounds its spectral deviation, and why the approximate term count is polynomial despite exponential exact support.
- **Dependencies and story role:** M09, M24–M25; closes the sparse-approximation construction.
- **Conceptual connection:** Sampling estimates a matrix in a uniform norm, not merely one transition or an average input.
- **Sources:** [Sparse approximation](../science/sparse-approximation.md).

### M27 — A joint locality–sparsity obstruction
- **Central question:** Can the two separate approximations for ordinary reflected Gray X be replaced by one with both optimal locality and polynomial count?
- **Understanding target:** Relate the isolated central transition to an approximation with both a degree and Fourier-support budget; interpret the obstruction that their degree times the logarithm of term count must grow linearly with register size.
- **Dependencies and story role:** M18, M20, M24–M26; joins the resource questions that earlier milestones treated separately.
- **Conceptual connection:** Small Pauli weight alone and few Pauli terms alone do not imply they are attainable simultaneously, even for one transverse axis.
- **Sources:** [Joint resources](../science/joint-resources.md).

### M28 — The exponential-in-square-root joint frontier
- **Central question:** How costly is retaining the optimal square-root locality of ordinary Gray X when the term count also matters?
- **Understanding target:** Understand the matching order of the logarithm of the term count at optimal-scale locality, and how polynomial approximation and low-degree sampling produce the corresponding upper representation.
- **Dependencies and story role:** M20, M25–M27; gives the constructive counterpart of the joint obstruction.
- **Conceptual connection:** The correct joint frontier is a statement about a specified approximation family, not a contradiction between separate polynomial-size and low-weight representations.
- **Sources:** [Joint resources](../science/joint-resources.md); [sparse approximation](../science/sparse-approximation.md).

### M29 — Read the guarantees at the right scale
- **Central question:** What survives normalization, basis choice and the distinction between exact and finite-error claims?
- **Understanding target:** Compare actual resources across the exact, one-axis robust, joint-axis and joint-resource results; explain how finite calculations illustrate algebraic identities but do not prove asymptotic converses.
- **Dependencies and story role:** M12, M16–M17, M20, M23, M26–M28; reconciles the narrative branches under their proper conditions.
- **Conceptual connection:** Uniform approximation of normalized generators gives a time-dependent evolution guarantee, but is not a fixed-error complexity theorem for arbitrary physical evolution, padding or compiled controls.
- **Sources:** [Model](../science/model.md); [exact count](../science/exact-count.md); [joint resources](../science/joint-resources.md).

### M30 — Global spin-encoding picture
- **Central question:** What does the complete analysis say about choosing a compact encoding for a higher spin?
- **Understanding target:** Explain exact support and two-site cost, the binary versus Gray locality separation, why both axes need a phase-aware treatment, why sparsity and locality must be charged jointly, and what questions remain outside the proven scopes.
- **Dependencies and story role:** M01–M29; synthesizes the project's scientific contribution rather than introducing another result.
- **Conceptual connection:** Representation choice redistributes distinct costs while preserving the physical spin; the optimality statements depend on which axes, encodings, norms and resources are specified.
- **Sources:** [Learning route](README.md); [model](../science/model.md); [exact count](../science/exact-count.md); [approximate locality](../science/approximate-locality.md); [joint gauge](../science/joint-gauge.md); [sparse approximation](../science/sparse-approximation.md); [joint resources](../science/joint-resources.md).
