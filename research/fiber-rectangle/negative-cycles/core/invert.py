"""Recover harmonic sums from exact spin gap coefficients at two odd sizes.

Only the spin path expansion from density.py supplies the input. The
inversion uses no precomputed harmonic sums. Direct sums check the results.
"""

from fractions import Fraction as Q
from math import comb, factorial
from density import series, charges
from pair import harmonic, c4, moments, spans
from soliton import factor

if not __debug__:
    raise RuntimeError("Run without -O")


def response(n, m):
    # At |eta|<1, F=gamma_n(eta)/(2 A_n). At eta=1 the analytic
    # continuation is gamma_n(1)/A_n. Only block spins flip along the
    # shortest path. Charges of the two active rows are +2, -2 and zeros.
    coeff = series((2, -2), n, m)
    assert coeff[0] == 1 and not any(coeff[1::2])
    return {j: coeff[j] * Q(n, 2) ** j * Q(n - 1, 2 * n) for j in range(2, m + 1, 2)}


def weight(n, m, j):
    # Coefficient of H_{n-1}^{(j)} in (n-1) E D^m/(2 n m!).
    return Q((j - 1) * (j - 2) * comb(2 * m - j - 3, m - 3), (m - 2) * n ** (m - j))


def invert(n, a, b):
    def inc(j):
        return Q(1, n**j) + Q(1, (n + 1) ** j)

    h = {2: a[2]}
    assert h[2] + inc(2) == b[2]
    for m in sorted(a)[1:]:
        # k=m-1 and k=m are the two new unknowns.
        va = a[m] - sum(weight(n, m, j) * h[j] for j in range(3, m - 1))
        vb = b[m] - sum(weight(n + 2, m, j) * (h.get(j, 0) + inc(j)) for j in range(3, m + 1))
        assert weight(n, m, m) == weight(n + 2, m, m) == m - 1
        assert weight(n, m, m - 1) == Q((m - 2) * (m - 3), n)
        h[m - 1] = (va - vb) / (weight(n, m, m - 1) - weight(n + 2, m, m - 1))
        h[m] = (va - weight(n, m, m - 1) * h[m - 1]) / (m - 1)
    return h


def h3_one_size(n):
    # 2-row pair response and 4-row signed difference at the same n.
    a = response(n, 4)
    p, m = (series(charges(4, s), n, 4) for s in (1, -1))
    c = (p[4] - m[4]) * Q(n**4, 16)
    u, v = a[2], a[4]
    x = Q(1, n)
    w = c * (1 - x) * (1 - 2 * x) * (1 - 3 * x) / 24 - u * u + (1 - x) * v
    h3 = (v - 3 * w) * n / 2
    assert c == c4(n) and w == harmonic(n, 4)
    assert h3 == harmonic(n, 3)
    return h3


def main():
    for n in range(5, 32, 2):
        a, b = (response(i, 14) for i in (n, n + 2))
        h = invert(n, a, b)
        assert h == {j: harmonic(n, j) for j in range(2, 15)}
        p = moments(n, 14)
        for j in a:
            assert a[j] * factorial(j) * 2 * n / (n - 1) == p[j]
        for eta in (Q(1, 7), Q(1, 2), Q(7, 8), Q(1)):
            f = factor((2 * eta, -2 * eta), n, Q)
            assert f == (spans(n, 2 * eta) + spans(n, -2 * eta)) / (n * (n - 1))
        if n >= 9:
            assert h3_one_size(n) == h[3]
        if n in (5, 9, 17):
            print("block sizes", n, n + 2)
            for j in (2, 3, 4, 5, 7):
                print("  harmonic", j, h[j])
            print("  scaled fourth responses", a[4], b[4])
    print("two-size reconstruction of degrees 2..14 for odd N = 5..31")
    print("one-size H3 reconstruction using two and four active rows, N = 9..31 odd")
    print("finite signed path products and the pair transform agree for four strengths")
    print("all rational inversions passed")


if __name__ == "__main__":
    main()
