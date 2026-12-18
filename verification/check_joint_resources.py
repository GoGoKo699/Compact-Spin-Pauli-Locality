"""Bounded exact checks of the joint locality/sparsity construction."""

from collections import Counter
from fractions import Fraction as F
from math import ceil, e, pi, sqrt
from random import Random


def mul(left, right):
    """Boolean Fourier multiplication: Z^u Z^v = Z^(u xor v)."""
    output = Counter()
    for u, a in left.items():
        for v, b in right.items():
            output[u ^ v] += a * b
    return {u: a for u, a in output.items() if a}


def add(left, right, scale=1):
    result = Counter(left)
    for u, a in right.items():
        result[u] += scale * a
    return {u: a for u, a in result.items() if a}


def evaluate(coefficients, label):
    return sum(c * (-1)**((label & v).bit_count() & 1) for v, c in coefficients.items())


def prefix_base(m, l):
    p = {0: 1 - F(l, 2*m)}
    p.update({1 << j: F(1, 2*m) for j in range(l)})
    assert sum(p.values()) == 1
    return p


def interpolation(m, l, a, R, f):
    """Tiny exact expanded test of f((1-s_l/m)^a); not the large-m sampler."""
    nodes = [F(i, R) for i in range(R + 1)]
    y = {0: F(1)}
    for _ in range(a):
        y = mul(y, prefix_base(m, l))
    result, budgets = {}, []
    for j, node in enumerate(nodes):
        den = F(1)
        term = {0: F(1)}
        budget = abs(f(node))
        for i, c in enumerate(nodes):
            if i != j:
                den *= node - c
                term = mul(term, add(y, {0: -c}))
                budget *= 1 + c
        result = add(result, term, f(node)/den)
        budgets.append(budget/abs(den))
    return result, budgets


class InterpolationSampler:
    """On-demand samples without enumerating Fourier support."""
    def __init__(self, m, l, a, R, f):
        self.a, self.R = a, R
        self.nodes = [F(i, R) for i in range(R+1)]
        self.base = prefix_base(m, l)
        self.budgets = []
        for j, node in enumerate(self.nodes):
            budget, den = abs(f(node)), F(1)
            for i, c in enumerate(self.nodes):
                if i != j:
                    den *= node - c
                    budget *= 1 + c
            self.budgets.append(budget / abs(den))
        self.signs = [(1 if f(node) >= 0 else -1) * (-1)**(R-j)
                      for j, node in enumerate(self.nodes)]
        self.L = sum(self.budgets)

    def draw(self, rng):
        j = rng.choices(range(self.R+1), weights=self.budgets, k=1)[0]
        sign, mask = self.signs[j], 0
        for i, node in enumerate(self.nodes):
            if i == j:
                continue
            if rng.random() < float(1 / (1+node)):
                for term in rng.choices(list(self.base), weights=list(self.base.values()), k=self.a):
                    mask ^= term
            else:
                sign = -sign
        return mask, sign


def value(coeff, x):
    result = F(0)
    for c in reversed(coeff):
        result = result*x + c
    return result


def chebyshev_filter(r):
    """Exact rational Q_r^2 antiderivative, used only for scalar finite checks."""
    previous, current = [1], [1, -2]
    for _ in range(2, r+1):
        following = [0] * (len(current)+1)
        for i, c in enumerate(current):
            following[i] += 2*c
            following[i+1] -= 4*c
        for i, c in enumerate(previous):
            following[i] -= c
        previous, current = current, following
    q = [F(-c, 2*r*r) for c in current[1:]]
    assert len(q) == r and q[0] == 1
    squared = [F(0)] * (2*r-1)
    for i, c in enumerate(q):
        for j, v in enumerate(q):
            squared[i+j] += c*v
    integral = [F(0)] + [v/F(i+1) for i, v in enumerate(squared)]
    normalizer = value(integral, F(1))
    assert normalizer > 0

    def f(y):
        return 1 - value(integral, 1-y)/normalizer

    return f, q, normalizer


def check_joint_resources():
    print("Joint-resource interpolation and low-degree signed sampler (finite):")
    rng = Random(62004)
    for m, a, R, l in [(6, 1, 2, 5), (8, 2, 3, 6), (10, 1, 4, 6)]:
        assert R <= m//2

        def f(y):
            return 1 - (1-y)**R

        coeff, budgets = interpolation(m, l, a, R, f)
        L = sum(budgets)
        assert sum(abs(v) for v in coeff.values()) <= L <= (4*e)**R
        for g in range(1 << l):
            y = (1 - F(g.bit_count(), m))**a
            assert evaluate(coeff, g) == f(y)
        assert all(v.bit_count() <= a*R for v in coeff)
        sampler = InterpolationSampler(m, l, a, R, f)
        assert sampler.L == L and sampler.budgets == budgets
        empirical = Counter()
        N = 8000
        for _ in range(N):
            v, sign = sampler.draw(rng)
            assert v.bit_count() <= a*R
            empirical[v] += sign/N
        # Normalized signed measure: generous fixed-seed smoke threshold,
        # independent of the potentially loose interpolation budget.
        error = sqrt(sum((empirical[v]-float(coeff.get(v, 0)/L))**2
                         for v in range(1 << l)))
        assert error < 0.09
        print(f"  m={m}, a={a}, R={R}, prefix={l}: exact interpolation, normalized sample L2 error {error:.6f}")

    # Actual integrated filter with modest scalar parameters. Rational
    # arithmetic avoids the coefficient-cancellation problems of floating-
    # point high-degree monomial polynomial integration.
    m, K, eta = 12, 4, F(1, 2)
    a = (K*K + m-1)//m
    delta = 1 - F(m-1, m)**a
    assert delta >= F(a, 2*m)
    r = ceil(pi*pi/sqrt(float(eta*delta)))
    R = 2*r-1
    f, q, J = chebyshev_filter(r)
    assert float(J) >= 1/(pi**4*r*r)
    for x in [F(i, 64) for i in range(65)]:
        observed = value(q, x)
        assert 0 <= observed <= 1
        if x:
            assert observed <= F(1, r*r)/x
    p = [f((1 - F(s, m))**a) for s in range(m+1)]
    assert p[0] == 1 and p[-1] == 0 and p[1] <= eta
    assert all(0 <= p[s+1] <= p[s] <= 1 for s in range(m))
    nodes = [F(j, R) for j in range(R+1)]
    values = [f(node) for node in nodes]
    for y in [(1-F(s, m))**a for s in [1, 3, 7]]:
        # Scalar exact Lagrange evaluation (no 2^m expansion).
        result = F(0)
        for j, node in enumerate(nodes):
            factor = F(1)
            for i, c in enumerate(nodes):
                if i != j:
                    factor *= (y-c)/(node-c)
            result += values[j]*factor
        assert result == f(y)
    print(f"  integrated filter: m={m}, K={K}, a={a}, R={R}, p(1)={float(p[1]):.7f}; exact monotonicity and interpolation")


if __name__ == "__main__":
    check_joint_resources()
