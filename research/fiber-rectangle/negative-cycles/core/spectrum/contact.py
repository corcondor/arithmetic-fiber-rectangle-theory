"""Exact tests for even orders, ties and the first visible level.
Research questions by Yuta Shibahara (corcondor).
Joint research by Yuta Shibahara and AI. Python 3.10+, NumPy via quartic.
"""

from itertools import product
from functools import cache
from quartic import same, triples

if not __debug__:
    raise RuntimeError("Keep assertions enabled")


def val(a, p):
    assert a
    k = 0
    while not a % p:
        k += 1
        a //= p
    return k


@cache
def hist(p, n, power, unit):
    q = p**n
    row = [0] * q
    x = [2 * unit * pow(t, power, q) % q for t in range(q)]
    for a, b in product(x, repeat=2):
        row[(a - b) % q] += 1
    return row


def addhist(out, h, scale):
    step = len(out) // len(h)
    assert step * len(h) == len(out)
    for j, a in enumerate(h):
        out[step * j] += scale * a


def model(p, n, b, D, C):
    # Scale by p^(3n) to compare exact exponent histograms.
    q = p**n
    e = val(D, p)
    N = n - b - e
    L = max(0, (N + D - 1) // D)
    A = (2 * N - 1) * L - D * L * (L - 1)
    R = (
        p * p
        + p * n * (p - 1)
        + (p - 1) ** 2 * (n * (n + 1) // 2 - A)
        - 2 * (p - 1) * L
    )
    out = [0] * q
    for j in range(n):
        m = n - b - D * j
        if 1 <= m <= e + 1:
            R -= 1 if m == e + 1 else p * p
            addhist(out, hist(p, m, D, C), p ** (2 * (n - m)))
    out[0] += R * p ** (2 * n - 2)
    return out


def general_tests():
    count = 0
    for p, n in ((5, 1), (5, 2), (5, 3), (5, 4), (7, 2), (7, 3), (11, 2), (13, 2)):
        q = p**n
        for D in (2, 4, 6, 2 * p, 2 * p * p):
            b = (n + D) % 2
            C = 2
            e = val(D, p)
            F = [
                (3 * x**5 + 2 * x + p**b * x**D * (C + p ** (e + 1) * x * x)) % q
                for x in range(q)
            ]
            pairs = triples(q, F)
            same(q, p, pairs, model(p, n, b, D, C))
            count += 1
    print(
        "analytic monomials and higher terms",
        count,
        "including two prime factors of the degree",
    )


def sign(x, p):
    return 1 if pow(x, (p - 1) // 2, p) == 1 else -1


def equal_shell(p, n, a, b):
    # Quadratic and quartic tie at valuation zero. f=a*x^2+b*x^4+p*x^6.
    q = p**n

    def f(x):
        return (a * x * x + b * x**4 + p * x**6) % q

    actual = triples(q, [(f(x) + 6 * x**5 - 1) % q for x in range(q)])
    pred = model(p, n, 0, 2, a)
    roots = [x for x in range(1, p) if (a + 2 * b * x * x) % p == 0]
    if roots:
        assert len(roots) == 2
        x = roots[0]
        for i in range(1, n):
            (x,) = [
                y
                for y in range(x, x + p ** (i + 1), p**i)
                if (a + 2 * b * y * y + 3 * p * y**4) % p ** (i + 1) == 0
            ]
        pred[0] += 4 * p * p ** (2 * n - 2)
        for v in [2 * f(x), -2 * f(x)]:
            pred[v % q] += 2 * p**n * sign(-2, p) ** n
    same(q, p, actual, pred)
    return bool(roots)


def tied_tests():
    count = [0, 0]
    for p, n in ((5, 2), (5, 3), (5, 4), (7, 2), (7, 3), (11, 2), (13, 2), (17, 2)):
        for a in (1, 2, 3):
            count[int(equal_shell(p, n, a, 1))] += 1
    assert min(count) > 0
    print("tied cases without/with two nonzero critical points", *count)


def axispairs(p, n, A, B):
    # Direct (h,y) grid, keeping multiplicities for z*h*y=0.
    import numpy as np

    q = p**n
    r = np.arange(q, dtype=np.int64)
    phi = (2 * (A * (r * r % q) + B * ((r * r % q) ** 2 % q))) % q
    v = np.array([val(i, p) if i else n for i in range(q)])
    histo = np.zeros(q, dtype=np.int64)
    for a in range(0, q, 64):
        i = r[a : a + 64, None]
        index = (phi[(i + r) % q] - phi[(i - r) % q]) % q
        weights = p ** np.minimum(v[i] + v, n)
        np.add.at(histo, index, weights)
    assert histo.sum() == p ** (2 * n - 2) * (
        p * p + p * n * (p - 1) + (p - 1) ** 2 * n * (n + 1) // 2
    )
    return histo.tolist()


def direct():
    for p in (5, 7):
        for s in range(3 if p == 5 else 2):
            first = s + 1 + 2 * (s // 2)
            for n in range(1, first + 1):
                q = p**n
                for unit in (1, 2):
                    H = axispairs(p, n, p**s * unit, p)
                    P = model(p, n, 1, 4, 1)
                    if first == n:
                        if s % 2:
                            levels = [2 * (unit * x * x + x**4) % p for x in range(p)]
                            data = [0] * p
                            for x, y in product(levels, repeat=2):
                                data[(x - y) % p] += 1
                            addhist(P, data, p ** (2 * n - 2))
                            addhist(P, hist(p, 1, 4, 1), -(p ** (2 * n - 2)))
                        else:
                            P[0] -= p * (p - 1) * p ** (2 * n - 2)
                    same(q, p, H, P)
    print("direct sum by valuation through the first distinguishing level passed")


if __name__ == "__main__":
    general_tests()
    tied_tests()
    direct()
