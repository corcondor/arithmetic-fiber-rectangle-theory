"""Finite soliton form factors, and the limit after the first differing cycle.

Uses a multiplicity DP over ordered-particle spacings in the internal
McGuire density. Comparison with bond energies and path sums is separate.
Decimals below are diagnostics for convergence, not interval enclosures.
"""

from collections import Counter
from decimal import Decimal as D, localcontext
from fractions import Fraction as Q
from itertools import product
from math import factorial, prod
from tunnel import weight, leading

if not __debug__:
    raise RuntimeError("Run without -O")

PI = D("3.1415926535897932384626433832795028841971693993751058209749445923078164")


def charges(h, sign):
    # Every balanced spin vector has this charge histogram by row symmetry.
    return tuple(
        sum(c[: h // 2]) - sum(c[h // 2 :]) for c in product((-1, 1), repeat=h) if prod(c) == sign
    )


def factor(values, N, number):
    """Average the product of gap transforms, conditional on the last label.

    dp[c] refers to a prefix with counts c of each nonzero charge.
    Loop over the zero-charge multiplicity separately to save space.
    """
    other = Counter(v for v in values if v)
    nz = sum(other.values())
    assert sum(values) == 0 and N >= len(values)
    labels = sorted(other)
    caps = tuple(other[v] for v in labels)
    info = []
    for c in product(*(range(n + 1) for n in caps)):
        nxt = []
        for i, x in enumerate(c):
            if x:
                a = list(c)
                a[i] -= 1
                nxt.append((x, tuple(a)))
        info.append((c, sum(c), sum(k * v for k, v in zip(c, labels)), nxt))
    dp = {}
    for zeros in range(N - nz + 1):
        for c, m, b, nxt in info:
            t = zeros + m
            if not t:
                dp[c] = number(1)
                continue
            val = zeros * dp[c] if zeros else number(0)
            for x, d in nxt:
                val += x * dp[d]
            val /= t
            if t < N:
                gap = t * (N - t)
                assert gap + b > 0
                val = val * gap / (gap + b)
            dp[c] = val
    return dp[caps]


def verify_finite():
    for h in (2, 4, 6):
        for sign in (1, -1):
            b = charges(h, sign)
            n = max(len(b) + 1, 2 * h + 1)
            padded = b + (0,) * (n - len(b))
            got = factor(b, n, Q)
            assert got == weight(tuple(sorted(padded))) / leading(n)
            assert got >= 1
            if h <= 4:
                print("exact h", h, "N", n, "sign", sign, "ratio", got)
    # Directly determine the centered coordinate coefficients for each gap.
    for n in (5, 9, 33):
        for j in range(1, n + 1):
            for t in range(1, n):
                c = Q(n if j <= t else 0, n) - Q(t, n)
                assert c * n / (t * (n - t)) == (Q(1, t) if j <= t else -Q(1, n - t))
        assert sum((2 * i - n - 1) ** 2 for i in range(1, n + 1)) == n * (n * n - 1) // 3
    print("ordered gap integrals agree with shortest paths")


def limit():
    with localcontext() as ctx:
        ctx.prec = 54
        for h, sizes in (
            (2, (9, 33, 129, 513, 2049)),
            (4, (9, 33, 129, 513, 2049)),
            (6, (33, 65, 129, 257)),
        ):
            a = h // 2
            delta = 2 ** (h - 1) * factorial(h - 1) * factorial(a - 1)
            zeta = PI**h / {2: 6, 4: 90, 6: 945}[h]
            limit = (-1) ** a * 4 * zeta / factorial(a - 1)
            print("h", h, "signed limit", f"{limit:.9f}")
            plus, minus = (charges(h, s) for s in (1, -1))
            for j in range(h):
                assert sum(x**j for x in plus) == sum(x**j for x in minus)
            assert sum(x**h for x in plus) - sum(x**h for x in minus) == (-1) ** a * (
                2**h
            ) * factorial(h)
            err = None
            for N in sizes:
                fp, fm = factor(plus, N, D), factor(minus, N, D)
                val = (fp - fm) * N**h / delta
                new = abs(val / limit - 1)
                print("  N", N, "scaled", f"{val:.9f}", "ratio", f"{val / limit:.9f}")
                assert val * limit > 0
                if err is not None:
                    assert new < err
                err = new
            assert err < D("0.10")
    print("all finite comparisons passed")


if __name__ == "__main__":
    verify_finite()
    limit()
