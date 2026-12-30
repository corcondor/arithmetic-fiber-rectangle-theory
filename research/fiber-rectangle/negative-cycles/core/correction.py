"""Enclose the scaled gap of the common zero-charge padding family.

Use outward integer rounding in the path DP. Compare to explicit
coefficients derived before the numerical tests. The convergence table
is diagnostic. The finite enclosures themselves use no special functions.
"""

from decimal import Decimal as D, localcontext
from collections import Counter
from itertools import product
from math import factorial, comb
from fractions import Fraction as Q

from soliton import PI, charges, factor
from density import series
from pair import c4

if not __debug__:
    raise RuntimeError("Run without -O")


def enclose(values, n, unit):
    b = Counter(v for v in values if v)
    assert sum(values) == 0 and n >= sum(b.values())
    labels = sorted(b)
    caps = tuple(b[x] for x in labels)
    info = []
    index = {}
    for c in product(*(range(x + 1) for x in caps)):
        prev = []
        for i, x in enumerate(c):
            if x:
                d = list(c)
                d[i] -= 1
                prev.append((x, index[tuple(d)]))
        index[c] = len(info)
        info.append((sum(c), sum(j * x for j, x in zip(c, labels)), prev))
    lo = [0] * len(info)
    hi = lo.copy()
    for zeros in range(n - sum(caps) + 1):
        for k, (m, total, prev) in enumerate(info):
            t = m + zeros
            if not t:
                lo[k] = hi[k] = unit
                continue
            x, y = zeros * lo[k], zeros * hi[k]
            for count, j in prev:
                x += count * lo[j]
                y += count * hi[j]
            num = 1 if t == n else t * (n - t)
            den = t * (num + total)
            assert den > 0
            lo[k] = x * num // den
            hi[k] = (y * num + den - 1) // den
    return Q(lo[-1], unit), Q(hi[-1], unit)


def scaled(h, n):
    bounds = [enclose(charges(h, s), n, 10**74) for s in (1, -1)]
    (low, u), (v, w) = bounds
    q = Q(n**h, 2 ** (h - 1) * factorial(h - 1) * factorial(h // 2 - 1))
    x, y = q * (low - w), q * (u - v)
    assert 0 <= y - x < Q(1, 10**45)
    if h <= 4 and n <= 33:
        exact = q * (factor(charges(h, 1), n, Q) - factor(charges(h, -1), n, Q))
        assert x <= exact <= y
    return x, y


def decimal(a):
    return D(a.numerator) / a.denominator


def zeta(s):
    # Euler transformation of the alternating Dirichlet series.
    a = [Q(1, j**s) for j in range(1, 206)]
    v = Q(0)
    k = 0
    while a:
        k += 1
        v += a[0] / 2**k
        a = [p - q for p, q in zip(a, a[1:])]
    return decimal(v / (1 - Q(2, 2**s)))


def constants():
    x, y, z, t, v = PI**2 / 6, zeta(3), PI**4 / 90, zeta(5), PI**6 / 945
    # L_h and first subleading terms in the graph normalization.
    a2 = -4 * x
    b2 = -4 * x + 4
    a4 = 4 * z
    b4 = 48 * z - 16 * x - 16 * y
    a6 = -2 * v
    b6 = -153 * v + 72 * z + 24 * x * y + 24 * t
    assert abs(a4 - a2**2 / 10) < D("1e-53") and abs(a6 - a2**3 / 140) < D("1e-53")
    # c4(n)/3 through n^-3 plus the degree six moment of the two fixed histograms.
    d2 = 8 - 104 * x - 80 * y + 244 * z + D(832) / 3 * v
    d3a = 8 * (D(8) / 3 - x / 3 + 6 * (1 - x + 2 * y) + 25 * (3 * z - 2 * x - 2 * y) + 45 * z)
    c2, c4first, c6first = -b2 / 2, 3 * b4, -120 * b6
    mixed = 48 * (4 * z + 8 * t - 12 * v)
    d3b = D(2) / 9 * c6first + D(16) / 3 * (2 * x * c4first + 12 * z * c2 + mixed)
    return {2: (a2, b2), 4: (a4, b4, d2, d3a + d3b), 6: (a6, b6)}


def extract(n, a):
    # The coefficient linear in the number of paired charges is twice c_2a,N.
    val = Q(0)
    for j in range(1, a + 1):
        c = series((1, -1) * j, n, 2 * a)[-1] * factorial(2 * a) * n ** (2 * a)
        val += Q((-1) ** (j - 1) * comb(a, j), 2 * j) * c
    return val


def main():
    for n in (9, 11, 15, 23, 37):
        e = extract(n, 2)
        assert e == c4(n)
        p, m = (series(charges(4, s), n, 4) for s in (1, -1))
        assert e == (p[-1] - m[-1]) * Q(n**4, 16)
    print("finite c4 from paired spin probes, parity tables and harmonic sums agrees")
    for n in (33, 35):
        p, m = (series(charges(6, s), n, 6) for s in (1, -1))
        assert extract(n, 3) == -(p[-1] - m[-1]) * Q(n**6, 64)
    print("finite c6 from three paired spin probes and six-row tables agrees")
    with localcontext() as ctx:
        ctx.prec = 64
        c = constants()
        for h in (2, 4, 6):
            print("h", h, "coefficients", *(f"{v:.15f}" for v in c[h]))
            if h == 2:
                ns = (9, 33, 129, 513, 2049, 8193)
            elif h == 4:
                ns = (9, 33, 129, 513, 2049, 8193, 16385)
            else:
                ns = (33, 129, 257, 513)
            for n in ns:
                x, y = scaled(h, n)
                assert (x * 10**24) // 1 == (y * 10**24) // 1
                value = decimal(x + y) / 2
                print(
                    "  N",
                    n,
                    "scaled",
                    f"{value:.24f}",
                    "N times excess",
                    f"{(value - c[h][0]) * n:.10f}",
                )
                approx = D(0)
                for j, w in enumerate(c[h]):
                    approx += w / n**j
                    if h == 4 and n in (129, 2049, 16385):
                        print(
                            "    order",
                            j,
                            "approx",
                            f"{approx:.15f}",
                            "error",
                            f"{value - approx:.8E}",
                        )
                if h == 4 and n > 500:
                    assert abs(value - approx) * n**4 < 50000
            if h == 4:
                assert abs(value - approx) < D("1e-11")
    print("all finite normalized intervals have width below 1e-45")
    print("numerical comparisons passed")


if __name__ == "__main__":
    main()
