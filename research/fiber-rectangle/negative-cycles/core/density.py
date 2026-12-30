"""Independent rational checks of the finite density and its contribution.

Polynomial identities are tested by convolution over rationals.
The series factor(Z) is evaluated by conditioning on the last charge
of a prefix, retaining Taylor coefficients through the requested degree.
"""

from fractions import Fraction as Q
from itertools import product
from math import factorial, prod
from collections import Counter

from soliton import charges, factor

if not __debug__:
    raise RuntimeError("Run without -O")


def convolve(a, b, k):
    res = [Q(0)] * (k + 1)
    for i, v in enumerate(a):
        for j, w in enumerate(b[: k + 1 - i]):
            res[i + j] += v * w
    return tuple(res)


def one(N, k):
    # Left and right sides via independently averaged rank transforms.
    def geom(q):
        return tuple(q**j for j in range(k + 1))

    res = [Q(0)] * (k + 1)
    for r in range(1, N + 1):
        a = (Q(1),)
        for t in range(1, N):
            a = convolve(a, geom(Q(1, t) if r <= t else -Q(1, N - t)), k)
        for i, v in enumerate(a):
            res[i] += v / N
    b = (Q(1),)
    for t in range(1, N):
        b = convolve(b, [Q(1, t**j) if j % 2 == 0 else 0 for j in range(k + 1)], k)
    assert tuple(res) == b
    assert b[2] == sum(Q(1, t * t) for t in range(1, N))
    # Check the partial product at nonzero rational w, off the Taylor origin.
    for w in (Q(2, 3), Q(-3, 7)):
        mean = (
            sum(
                prod(1 / (1 - w / t) if r <= t else 1 / (1 + w / (N - t)) for t in range(1, N))
                for r in range(1, N + 1)
            )
            / N
        )
        assert mean == prod(1 / (1 - w * w / (t * t)) for t in range(1, N))
    return b[2]


def series(values, N, k):
    b = Counter(values)
    b[0] += N - len(values)
    keys = sorted(b)
    dp = {}
    for p in product(*(range(b[v] + 1) for v in keys)):
        t = sum(p)
        if not t:
            dp[p] = (Q(1),) + (Q(0),) * k
            continue
        row = [Q(0)] * (k + 1)
        for i, c in enumerate(p):
            if c:
                prev = dp[p[:i] + (c - 1,) + p[i + 1 :]]
                for j, v in enumerate(prev):
                    row[j] += v * c / t
        z = sum(x * y for x, y in zip(p, keys))
        if t < N:
            q = -Q(z, t * (N - t))
            row = convolve(row, [q**j for j in range(k + 1)], k)
        dp[p] = tuple(row)
    return dp[tuple(b[v] for v in keys)]


def main():
    for n in range(2, 24):
        one(n, 8)
    print("rank transforms at two nonzero arguments and through degree 8 verified N 2 to 23")
    for h, n in [(2, 5), (2, 21), (4, 9), (4, 17), (4, 41), (6, 33)]:
        pair = []
        for sign in (1, -1):
            b = charges(h, sign)
            y = series(b, n, h + 2)
            assert y[0] == 1 and not any(y[1::2]) and min(y) >= 0
            p2 = sum(v * v for v in b)
            assert y[2] == sum(Q(1, t * t) for t in range(1, n)) * p2 / (n * (n - 1))
            exact = factor(b, n, Q)
            assert exact >= sum(y)
            assert (exact == 1) == (not p2)
            assert (exact > 1 + y[2]) == bool(p2)
            pair.append(y)
        delta = [x - y for x, y in zip(*pair)]
        assert not any(delta[:h])
        c = delta[h] * n**h * (-1) ** (h // 2) / 2**h
        assert c > 0
        if h == 2:
            assert c == 2 * n * sum(Q(1, t * t) for t in range(1, n)) / (n - 1)
        kappa = c / Q(2 * factorial(h - 1))
        print("h", h, "N", n, "c_h,N / (2 (h-1)!)", f"{float(kappa):.9f}")
    print("quadratic lower bound and first moment differences verified")


if __name__ == "__main__":
    main()
