# Finite checks

From the repository root, run:

```bash
python -m pip install -r verification/requirements.txt
python verification/check_spin.py
```

The script uses the normalized spin generators in the scientific account, with
the level index increasing along the raising ladder. It represents Pauli
coefficients by Hermitian X/Z masks and a finite Walsh transform, rather than
allocating each dense Pauli string.

## What is checked

- Binary and reflected-Gray transverse and longitudinal Pauli support counts
  for one spin, for one through eight qubits. The two-site Heisenberg formula
  is checked against direct matrix construction for one through three qubits
  per spin. The transverse absolute coefficient-sum bounds are also checked.
- The unique rational center amplitude and its nonzero rational component in
  every eligible central-mask coefficient, in five seeded random
  signed-permutation cases per width from one through seven qubits. These
  components are checked with integer squarefree-radical arithmetic rather than
  a floating-point nonzero threshold.
- The exact, phase-invariant, squared-amplitude parity coefficient for two
  through ten qubits, with additional seeded complex-gauge matrix checks
  through six qubits. The parity signal exceeds the squared-amplitude error
  allowance at the fixed operator error discussed in the scientific account.
- The explicit Gray approximate-prefix selector, top-bit amplitude truncation,
  and balanced-sign gauge for two through eight qubits. The approximants are
  Hermitian, and direct maximum absolute row sums meet the proved operator
  error bounds. The test uses low truncation precision to exercise actual
  dropped bits rather than claiming these finite examples resolve optimal
  locality. A finite Pauli-support scan checks the stated weight upper bounds.
- The Taylor-series sparse sampler. Its expected coefficients are computed
  independently by a small XOR-convolution calculation and checked against the
  direct truncated spin matrix. The exact finite Taylor truncation satisfies
  its row-sum bound. A seeded sample run at four qubits is a reproducible
  implementation smoke test, not a new statistical guarantee.

- The joint sparsity/locality construction: exact rational interpolation on
  small Boolean prefixes for monotone bounded low-degree polynomials, comparing
  the expanded Fourier absolute coefficient sum to its interpolation sampling
  budget and the upper bound. An on-demand sampler checks degree and uses a
  seeded normalized-signed-measure smoke test. The actual integrated Chebyshev
  filter is also checked at one modest scalar instance by exact rational
  integration, monotonicity and interpolation evaluation. The asymptotic
  lower bound on the joint resource tradeoff is analytic; these finite tests
  do not certify it numerically.

The script uses fixed seeds, caps explicitly allocated matrices, and requires
only Python 3.10+ and NumPy. It prints a separate line for each finite check and
ends with `All finite checks passed.` when successful.

The finite checks are not an asymptotic proof, a general circuit-cost claim, or
a hardware experiment. See the scientific account for the analytic theorems,
error regime, and resource assumptions.
