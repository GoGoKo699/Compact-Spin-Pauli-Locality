"""Finite, reproducible checks of compact higher-spin Pauli statements.

These tests check finite instances and implementation identities. They do not
replace the analytic asymptotic proofs. Only NumPy is required.
"""

from collections import Counter
from fractions import Fraction
from math import acosh, acos, ceil, cos, cosh, sqrt
from random import Random
import numpy as np


ATOL = 1e-11


def gray(x):
    return x ^ (x >> 1)


def ungray(g):
    b = g
    while g:
        g >>= 1
        b ^= g
    return b


def parity(n):
    return n.bit_count() & 1


def fwht(values):
    """Normalized Walsh transform for real or complex arrays."""
    a = np.array(values, dtype=complex, copy=True)
    d = len(a)
    block = 1
    while block < d:
        q = a.reshape(-1, 2 * block)
        lo, hi = q[:, :block].copy(), q[:, block:].copy()
        q[:, :block] = lo + hi
        q[:, block:] = lo - hi
        block *= 2
    return a / d


def phase(v, w):
    """P(v,w) = i**popcount(v&w) X^v Z^w is Hermitian."""
    return (1j) ** (v & w).bit_count()


def spin_matrices(m, labels=None, gauge=None):
    d = 1 << m
    if labels is None:
        labels = list(range(d))
    if gauge is None:
        gauge = np.ones(d)
    gauge = np.asarray(gauge)
    ax = np.zeros((d, d), complex)
    ay = np.zeros_like(ax)
    az = np.zeros_like(ax)
    for t, label in enumerate(labels):
        az[label, label] = (2 * t - d + 1) / d
    for t in range(1, d):
        a, b = labels[t - 1], labels[t]
        edge = sqrt(t * (d - t)) / d * gauge[t] * gauge[t - 1].conjugate()
        ax[b, a], ax[a, b] = edge, edge.conjugate()
        ay[b, a], ay[a, b] = -1j * edge, 1j * edge.conjugate()
    return ax, ay, az


def pauli_coefficients(h, tol=1e-12):
    """Read only occupied XOR diagonals; no 4^m dense Pauli matrices."""
    d = len(h)
    x = np.arange(d)
    found = {}
    for v in range(d):
        f = h[x ^ v, x]
        if not np.any(f):
            continue
        for w, c in enumerate(fwht(f)):
            if abs(c) > tol:
                actual = c / phase(v, w)
                assert abs(actual.imag) < ATOL
                found[v, w] = actual.real
    return found


def from_paulis(coeff, d):
    h = np.zeros((d, d), complex)
    x = np.arange(d)
    for (v, w), c in coeff.items():
        signs = np.array([(-1) ** parity(int(a) & w) for a in x])
        h[x ^ v, x] += c * phase(v, w) * signs
    return h


def check_exact_counts():
    print("Exact standard binary / reflected Gray supports (finite):")
    for m in range(1, 9):
        d = 1 << m
        expected_xy = (m + 1) * d // 4
        expected_two_site = 2 * expected_xy**2 + m**2
        for labels in [list(range(d)), [gray(t) for t in range(d)]]:
            matrices = spin_matrices(m, labels)
            coeffs = [pauli_coefficients(h) for h in matrices]
            counts = [len(c) for c in coeffs]
            assert counts == [expected_xy, expected_xy, m], (m, counts)
            assert sum(counts) == len(set().union(*(set(c) for c in coeffs)))
            assert all(sum(abs(v) for v in c.values()) <= m + ATOL for c in coeffs[:2])
            # Explicit check of the tensor Hamiltonian, only at tractable sizes.
            if m <= 3:
                two = sum(np.kron(h, h) for h in matrices)
                assert len(pauli_coefficients(two)) == expected_two_site
                assert np.max(np.abs(from_paulis(coeffs[0], d) - matrices[0])) <= ATOL
        print(f"  m={m}: x/y={expected_xy}, z={m}, two-site formula={expected_two_site}")


def squarefree_part(n):
    """Return integer a,r with sqrt(n)=a sqrt(r), r squarefree."""
    a, r, p = 1, 1, 2
    while p * p <= n:
        exponent = 0
        while n % p == 0:
            n //= p
            exponent += 1
        a *= p ** (exponent // 2)
        if exponent & 1:
            r *= p
        p += 1
    return a, r * n


def check_signed_permutations():
    print("Signed permutation center-mask checks (exact integer radical components):")
    rng = Random(39111)
    for m in range(1, 8):
        d = 1 << m
        radicals = {t: squarefree_part(t * (d - t)) for t in range(1, d)}
        assert [t for t, (_, r) in radicals.items() if r == 1] == [d // 2]
        for _ in range(5):
            labels = list(range(d))
            rng.shuffle(labels)
            gauge = [rng.choice([-1, 1]) for _ in labels]
            center = d // 2
            v = labels[center] ^ labels[center - 1]
            matching = [t for t in range(1, d) if labels[t] ^ labels[t - 1] == v]
            certified = []
            for w in range(d):
                if parity(v & w):
                    continue
                # Walsh numerator before the common positive 1/d^2 and
                # unit-modulus Pauli phase; coefficients of squarefree radicals.
                components = Counter()
                for t in matching:
                    a, r = radicals[t]
                    signs = sum((-1) ** parity(x & w) for x in (labels[t], labels[t - 1]))
                    components[r] += a * gauge[t] * gauge[t - 1] * signs
                assert abs(components[1]) == d
                certified.append(w)
            assert len(certified) == d // 2
            # Complement Z-mask gives full Pauli weight.
            assert ((d - 1) ^ v) in certified
        print(f"  m={m}: all {d//2} central-mask terms certified in each of 5 cases")


def check_parity_signal():
    print("Fixed-Gray transverse squared-amplitude parity (exact rational):")
    rng = Random(10992)
    for m in range(2, 11):
        d = 1 << m
        signal = Fraction(0)
        for t in range(1, d, 2):
            a, b = gray(t - 1), gray(t)
            assert (a ^ b) == 1
            if not (a & 1):
                signal += (-1) ** parity(a >> 1) * Fraction(4 * t * (d - t), d**2)
        signal /= d // 2
        M = d // 4
        expected = Fraction(1, 3) + Fraction(1, 24 * M**2)
        assert abs(signal) == expected
        if m <= 6:
            theta = np.array([rng.uniform(-3.14, 3.14) for _ in range(d)])
            ax, ay, _ = spin_matrices(m, [gray(t) for t in range(d)], np.exp(1j * theta))
            R = ax + 1j * ay
            numeric = sum(
                (-1) ** parity(x >> 1) * abs(R[x ^ 1, x])**2 for x in range(0, d, 2)
            ) / (d // 2)
            assert abs(numeric - float(signal)) < ATOL
        # Fixed epsilon=1/64: the squared-error allowance cannot erase parity.
        eps = Fraction(1, 64)
        assert 4 * eps + 4 * eps**2 < expected
        print(f"  m={m}: |parity|={expected} (> 4 eps + 4 eps^2)")


def cheb_ratio(x, x0, degree):
    if x >= 1:
        val = cosh(degree * acosh(x))
    elif x <= -1:
        val = (-1) ** degree * cosh(degree * acosh(-x))
    else:
        val = cos(degree * acos(x))
    return val / cosh(degree * acosh(x0))


def monotone_selector_values(m, eta):
    """Evaluate the constructive Chebyshev product / discrete-tail polynomial."""
    q = np.ones(m + 1)
    degree = 0
    a = 1
    while 2 * a <= m:
        target = min(0.25, 0.1 * sqrt(eta)) if a == 1 else 0.25
        x0 = (m + a) / (m - a)
        r = ceil(acosh(1 / target) / acosh(x0))
        degree += r
        for s in range(m + 1):
            q[s] *= cheb_ratio((m + a - 2 * s) / (m - a), x0, r)
        a *= 2
    p = np.cumsum(q[::-1] ** 2)[::-1]
    return p / p[0], 2 * degree + 1


def split_high_bits(m, h):
    """Bit indices h,...,m-1, split into disjoint, nearly equal halves."""
    count = (m - h + 1) // 2
    first = sum(1 << j for j in range(h, h + count))
    second = sum(1 << j for j in range(h + count, m))
    return first, second


def gauge_for_gray(m):
    """Assign each path edge sign equal to parity of its first high-bit half."""
    d = 1 << m
    signs = np.ones(d)
    for t in range(1, d):
        h = (t & -t).bit_length()
        first, _ = split_high_bits(m, h)
        signs[t] = signs[t - 1] * (-1) ** parity(gray(t - 1) & first)
    return signs


def gray_rows(m, eta, K, balanced):
    """Construct matrices from approximate Gray selectors and top-bit amplitudes."""
    d = 1 << m
    p, degree = monotone_selector_values(m, eta)
    assert p[0] == 1 and p[1] <= eta and np.all(np.diff(p) <= ATOL)
    ax = np.zeros((d, d), complex)
    ay = np.zeros_like(ax)
    az = np.zeros_like(ax)
    for g in range(d):
        b = ungray(g)
        z = (2 * ((b >> max(m - K, 0)) << max(m - K, 0)) - d + 1) / d
        az[g, g] = z
        for h in range(1, m + 1):
            if h == 1:
                selector = 1.0
            else:
                s = (g & ((1 << (h - 2)) - 1)).bit_count()
                bit = (g >> (h - 2)) & 1
                selector = p[s] - p[s + bit]
            cutoff = max(h, m - K)
            u = (((b >> cutoff) << cutoff) + (1 << (h - 1))) / d
            amp = selector * sqrt(u * (1 - u))
            a, c = split_high_bits(m, h) if balanced else (0, ((1 << m) - 1) ^ ((1 << h) - 1))
            mask = 1 << (h - 1)
            # x gets parity of a; y gets parity of c and orientation of the flip.
            ax[g ^ mask, g] = amp * (-1) ** parity(g & a)
            ay[g ^ mask, g] = -1j * amp * (-1) ** parity(g & (c | mask))
    return (ax, ay, az), degree


def check_gray_approximants():
    print("Gray magnitude / balanced-gauge approximants (finite row-sum certificates):")
    eta = 1 / 256
    for m in range(2, 9):
        d = 1 << m
        K = 5
        labels = [gray(t) for t in range(d)]
        for balanced in [False, True]:
            gauge = gauge_for_gray(m) if balanced else np.ones(d)
            targets = spin_matrices(m, labels, gauge)
            approximants, degree = gray_rows(m, eta, K, balanced)
            row_bounds = []
            for i, (target, approx) in enumerate(zip(targets, approximants)):
                assert np.max(np.abs(approx - approx.conj().T)) < ATOL
                row = np.max(np.sum(np.abs(target - approx), axis=1))
                limit = 2 ** (1-K) if i == 2 else eta + 2 * 2 ** (-K/2)
                assert row <= limit + ATOL, (m, balanced, i, row, limit)
                row_bounds.append(row)
                data = pauli_coefficients(approx)
                high = ceil((m - 1) / 2) if balanced else (m-1 if i == 1 else 0)
                bound = K if i == 2 else 1 + degree + K + high
                assert all((v | w).bit_count() <= bound for v, w in data)
            if balanced:
                print(f"  m={m}: x/y/z max row-errors {np.round(row_bounds, 7)}; selector degree <= {degree}")


def taylor_coefficients(K):
    """Positive a_k: sqrt(1-z^2)=1-sum a_k z^(2k)."""
    coeff = [1.0]
    a = 0.5
    for k in range(1, K + 1):
        coeff.append(a)
        a *= (2 * k - 1) / (2 * (k + 1))
    return coeff


def truncated_target(m, axis, K):
    """Direct path matrix for the truncated Taylor expansion, using binary labels."""
    d = 1 << m
    a = taylor_coefficients(K)
    H = np.zeros((d, d), complex)
    for t in range(1, d):
        z = 2 * t / d - 1
        f = 0.5 * (1 - sum(a[k] * z ** (2 * k) for k in range(1, K + 1)))
        H[t, t-1] = f if axis == "x" else -1j * f
        H[t-1, t] = H[t, t-1].conjugate()
    return H


class TaylorSampler:
    """Sample a scaled signed Hermitian Pauli, without enumerating Pauli support."""
    def __init__(self, m, axis, K):
        self.m, self.axis, self.K = m, axis, K
        a = taylor_coefficients(K)
        self.upper_weights, self.k_weights, self.h_weights = [], [], []
        for h in range(1, m + 1):
            r = m - h
            upper = [2.0 ** (j-r) for j in range(r)]
            mass = sum(upper)
            w = [a[k] * mass ** (2*k) for k in range(K + 1)]
            self.upper_weights.append(upper)
            self.k_weights.append(w)
            self.h_weights.append(0.5 * sum(w))
        self.L = sum(self.h_weights)

    def draw(self, rng):
        h = rng.choices(range(1, self.m + 1), weights=self.h_weights, k=1)[0]
        v = (1 << h) - 1
        B = (1 << (h-1)) - 1  # pre-carry lower-bit word
        lower = rng.randrange(1 << (h - 1))
        desired_parity = int(self.axis == "y")
        lower |= (desired_parity ^ parity(lower)) << (h - 1)
        k = rng.choices(range(self.K + 1), weights=self.k_weights[h-1], k=1)[0]
        upper = 0
        if k:
            for j in rng.choices(range(self.m - h), weights=self.upper_weights[h-1], k=2*k):
                upper ^= 1 << j
        w = lower | (upper << h)
        coefficient_sign = (-1) ** parity(B & lower)
        if self.axis == "y":
            coefficient_sign *= -1j
        if k:
            coefficient_sign *= -1
        coefficient_sign /= phase(v, w)
        assert abs(coefficient_sign.imag) < ATOL
        assert abs(abs(coefficient_sign.real) - 1) < ATOL
        return (v, w), coefficient_sign.real


def expected_sampler_coefficients(sampler):
    """Small-m exact-distribution calculation by XOR convolution, for testing only."""
    m, axis, K = sampler.m, sampler.axis, sampler.K
    out = Counter()
    for h in range(1, m+1):
        v = (1 << h) - 1
        B = (1 << (h-1)) - 1
        r = m - h
        probs = np.zeros(1 << r)
        probs[0] = 1
        row = sampler.upper_weights[h-1]
        mass = sum(row)
        accum = probs.copy()
        for k in range(1, K+1):
            if not mass:
                break
            for _ in range(2):
                updated = np.zeros_like(probs)
                index = np.arange(len(probs))
                for j, weight in enumerate(row):
                    updated[index ^ (1 << j)] += probs * weight / mass
                probs = updated
            accum -= sampler.k_weights[h-1][k] * probs
        for lower in range(1 << h):
            if parity(lower) != int(axis == "y"):
                continue
            for upper, coefficient in enumerate(accum):
                w = lower | (upper << h)
                sign = (-1) ** parity(B & lower)
                if axis == "y":
                    sign *= -1j
                sign /= phase(v, w)
                assert abs(sign.imag) < ATOL
                out[v, w] += sign.real * coefficient / (1 << h)
    return out


def check_sparse_sampler():
    print("Sparse Taylor sampler (exact small distribution + fixed-seed smoke test):")
    m, K = 4, 12
    d = 1 << m
    rng = Random(841995)
    targets = spin_matrices(m)
    tail = 1 - sum(taylor_coefficients(K)[1:])
    for i, axis in enumerate(("x", "y")):
        sampler = TaylorSampler(m, axis, K)
        assert sampler.L <= m + ATOL
        expected = expected_sampler_coefficients(sampler)
        exact = truncated_target(m, axis, K)
        assert np.max(np.abs(from_paulis(expected, d) - exact)) < ATOL
        row = np.max(np.sum(np.abs(exact - targets[i]), axis=1))
        assert row <= tail + ATOL
        r = Counter()
        N = 24000
        for _ in range(N):
            key, sign = sampler.draw(rng)
            r[key] += sampler.L * sign / N
        empirical = from_paulis(r, d)
        norm = np.linalg.norm(empirical - exact, ord=2)
        # A generous fixed-seed smoke threshold, not a new confidence guarantee.
        assert norm < 0.25
        print(f"  {axis}: unsigned weight={sampler.L:.7f}, empirical error={norm:.7f}, Taylor row bound={row:.7f}")


def main():
    check_exact_counts()
    check_signed_permutations()
    check_parity_signal()
    check_gray_approximants()
    check_sparse_sampler()
    from check_joint_resources import check_joint_resources
    check_joint_resources()
    print("All finite checks passed.")


if __name__ == "__main__":
    main()
