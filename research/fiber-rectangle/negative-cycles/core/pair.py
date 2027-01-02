"""Exact internal pair law of the McGuire gas in the units of soliton.pdf.

Compare the linear-length pole sum, a path recurrence, direct products
over all intervals of ordered particles, and a deformed scalar ODE.
All asserted identities in this file are rational.
"""

from fractions import Fraction as Q
from math import factorial, prod, comb

if not __debug__:
    raise RuntimeError("Run without -O")


def lambdas(n):
    return [j * (n - j) for j in range(1, n)]


def spans(n, z):
    """Sum of E exp(z |X_i-X_j|/n) over all unordered pairs."""
    return (
        Q(n * (n - 1), 2)
        + (n - 1) * z
        + sum(z**2 / (v - z) + (n * n - 4 * v) * z**2 / (2 * (v - z) ** 2) for v in lambdas(n))
    )


def direct(n, z):
    w = [v / (v - z) for v in lambdas(n)]
    return sum(prod(w[i:j]) for j in range(1, n) for i in range(j))


def recurrence(n, z):
    s = t = Q(0)
    for v in lambdas(n):
        t = (1 + t) * v / (v - z)
        s += t
    return s


def moments(n, m):
    """Normalized absolute distance moments through degree m, by gap products."""
    t = [Q(0)] * (m + 1)
    s = t.copy()
    for v in lambdas(n):
        t[0] += 1
        for j in range(1, m + 1):
            t[j] += t[j - 1] / v
        for j in range(m + 1):
            s[j] += t[j]
    return [x * factorial(k) * n**k / comb(n, 2) for k, x in enumerate(s)]


def harmonic(n, k):
    return sum(Q(1, j**k) for j in range(1, n))


def formula(n, m):
    """Partial fractions in the cut index, m >= 2."""
    if m == 2:
        return 4 * n * harmonic(n, 2) / (n - 1)
    return Q(2 * factorial(m) * n, (n - 1) * (m - 2)) * sum(
        (k - 1) * (k - 2) * comb(2 * m - k - 3, m - 3) * harmonic(n, k) / n ** (m - k)
        for k in range(3, m + 1)
    )


def ode(n, z, b):
    # theta(theta-n) P = (z w + u theta w) P modulo x^n
    u = b * (b - 1)
    p = [Q(1)]
    for j in range(1, n + 1):
        q = sum((z + u * i) * p[j - i] for i in range(1, j + 1))
        if j < n:
            p.append(q / (j * (j - n)))
    a = [z + (j + b) * (j + b - n) for j in range(n)]
    assert q == prod(a) / prod(j * (j - n) for j in range(1, n))
    v = [sum(p[i] * p[j - i] for i in range(j + 1)) for j in range(n)]
    du = sum(i * v[n - i] for i in range(1, n + 1))
    ddu = sum(i * i * v[n - i] for i in range(1, n + 1))
    assert z * du + u * ddu == n * q
    assert du * (2 * b - 1) == q * sum((2 * (j + b) - n) / a[j] for j in range(n))
    if not b:
        assert (ddu - du) * z == 2 * q * spans(n, z)


def variance(n):
    """Castin, arXiv:0807.2194, Eqs. (34)-(38), with length scale one."""
    # Formula in that paper multiplies S1 + S2 + S3 by n^4.
    s1 = s2 = s3 = Q(0)
    for i in range(1, n):
        row = [Q(1, n * (n - min(i, j)) * max(i, j)) for j in range(1, n)]
        s1 += 4 * sum(row) ** 2
        s2 += 8 * row[i - 1] * sum(row) + 2 * sum(x * x for x in row)
        s3 += 6 * row[i - 1] ** 2
    return n**4 * (s1 + s2 + s3)


def variance_fast(n):
    u, v, w = (harmonic(n, s) for s in (2, 3, 4))
    return 4 * n**2 * (5 * w - 2 * u**2) + 16 * n * v


def c4(n):
    """P4 coefficient in E(sum b_i X_i)^4 for total charge zero."""
    assert n >= 4
    x = Q(1, n)
    u, v, w = (harmonic(n, s) for s in (2, 3, 4))
    return 24 * (u * u + w - (1 - x) * (3 * w + 2 * x * v)) / ((1 - x) * (1 - 2 * x) * (1 - 3 * x))


def static(n, k):
    # Re sum over unordered pairs at real wave number k.
    y = (n * k) ** 2
    s = Q(n * (n - 1), 2)
    for v in lambdas(n):
        s -= y * v / (v * v + y) + Q(n * n - 4 * v, 2) * y * (v * v - y) / (v * v + y) ** 2
    return 1 + 2 * s / n


def complex_recurrence(n, k):
    # E(exp(ik|X_i-X_j|)) evaluated as pairs of rationals.
    a = b = s = Q(0)
    x = n * k
    for v in lambdas(n):
        a, b = (
            ((1 + a) * v - b * x) * v / (v * v + x * x),
            (b * v + (1 + a) * x) * v / (v * v + x * x),
        )
        s += a
    return 1 + 2 * s / n


def main():
    for n in range(2, 39):
        for z in (Q(1, 7), Q(-7, 3), Q(7, 8)):
            p = spans(n, z)
            assert p == recurrence(n, z)
            if n <= 15:
                assert direct(n, z) == p
        if n <= 24:
            for b in (Q(0), Q(1, 3), Q(-1, 7)):
                ode(n, Q(-5, 11), b)
        q = moments(n, 10)
        assert q[:2] == [1, 2]
        for m in range(2, 11):
            assert q[m] == formula(n, m), (n, m, q[m], formula(n, m))
        assert q[2] == 4 * n * harmonic(n, 2) / (n - 1)
        assert q[3] == 24 * n * harmonic(n, 3) / (n - 1)
        assert q[4] == 48 * (3 * n * harmonic(n, 4) + 2 * harmonic(n, 3)) / (n - 1)
        assert variance_fast(n) == variance(n)
        for k in (Q(0), Q(3, 8), Q(7, 3), Q(10**4)):
            f = static(n, k)
            assert 0 < f <= n and f == complex_recurrence(n, k)
        assert abs((f - 1) * k * k - Q(n * n - 1, 3 * n * n)) < Q(1, 10**6)
    print("linear sum and spacing recurrence, N = 2..38, three rational arguments")
    print("all ordered intervals through N = 15, ODE obstruction and derivatives through N = 24")
    print("absolute moments through degree ten, variance and static structure factor checked")
    print("N  absolute third moment  absolute fourth moment  Var(sum X_i^2)")
    for n in (2, 3, 4, 5, 9):
        d = moments(n, 4)
        print(n, d[3], d[4], variance_fast(n))
    print("structure factor normalized per particle")
    for n in (3, 9, 33, 129):
        print(n, " ".join(f"{float(static(n, k)):.9f}" for k in map(Q, (0, 1, 2, 4, 8))))
    print("all rational pair-law checks passed")


if __name__ == "__main__":
    main()
