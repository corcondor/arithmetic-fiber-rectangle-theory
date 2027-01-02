"""Interval for the limiting switch at relative degree 3/4.

Rational operations only. Integrate an expansion on a half interval.
The arithmetic error budget is proved in Part IX and checked below.
"""
from fractions import Fraction as Q
from math import factorial

if not __debug__:
    raise RuntimeError("Run without -O")

M = 88
P = 2**112
ERR = Q(1, 2**72)


def pow_two(t):
    """Enclose 2**(-2t) via logarithm and exponential series."""
    n = 44
    lower = sum(Q(2, (2 * j + 1) * 3 ** (2 * j + 1)) for j in range(n))
    upper = lower + Q(9, 4 * 3 ** (2 * n + 1))
    x = 2 * t * lower
    y = 2 * t * upper
    assert 0 < x <= y < 1
    a = sum(x**j / factorial(j) for j in range(34))
    b = sum(y**j / factorial(j) for j in range(34)) + Q(2, factorial(34))
    # Round outwards first to keep subsequent fractions small.
    return Q(P // b, P), Q(-((-P) // a), P)


def beta_half(a, b):
    terms = []
    f = Q(1)
    cum = acc = Q(0)
    for j in range(M):
        assert abs(f) <= 1
        cum += f / (j + a)
        acc += f / ((j + a) * 2**j)
        terms.append((a + j, 2 * cum / ((j + a) * 2**j)))
        f *= (j + 1 - b) / (j + 1)
    tail = Q(2, M * 2**M)
    assert acc > tail
    return terms, acc - tail, acc + tail


def coefficients(terms, lower_bound, h):
    a = [(Q(j), -Q(1, j * 2**j)) for j in range(1, M + 1)]
    # Both tails together are at most 17 * 2^-M.
    error = Q(17, 2**M)
    for power, coef in terms:
        p, q = sorted((coef * lower_bound, coef * h))
        r = Q((p * P) // 1, P)
        error += q - r
        a.append((power, r))
    assert error < ERR
    assert sum(abs(c) for _, c in a) <= 64
    return a


def interval(t):
    assert Q(1, 4) <= t <= Q(3, 10)
    a, b = Q(3, 4) - t, Q(3, 4) + t
    x, y = pow_two(t)
    p, amin, amax = beta_half(a, b)
    q, bmin, bmax = beta_half(b, a)
    lo, hi = amin + x * bmin, amax + y * bmax
    assert 1 <= lo <= hi and 0 < x <= y <= 1
    f = coefficients(p, 1 / hi, 1 / lo)
    g = coefficients(q, x / hi, y / lo)

    # Integrate -log(v) plus a linear combination of v^p - 1.
    mean = Q(1)
    moment = Q(2)
    for z, c in f + g:
        mean += c * (1 / (1 + z) - 1) / 2
        moment += c * (1 / (1 + z) ** 2 - 1)
    integer = 0
    for z, c in f:
        for w, d in g:
            term = c * d * (1 / (1 + z + w) - 1 / (1 + z) - 1 / (1 + w) + 1)
            integer += (P * term) // 1
    val = moment - mean**2 + Q(integer, P)
    return val - 262 * ERR, val + 262 * ERR + Q(len(f) * len(g), P)


def main():
    scale = 10**13
    unit = 10**18
    for i in (2881103883620, 2881103883621):
        lo, hi = interval(Q(i, scale))
        lower_bound, r = (unit * lo) // 1, -((-unit * hi) // 1)
        print("t", i, "/", scale, "slope in [", lower_bound, ",", r, "] /", unit)
        if i % 2:
            assert r < 0
        else:
            assert lower_bound > 0
    print("unique limiting zero bracketed")


if __name__ == "__main__":
    main()
