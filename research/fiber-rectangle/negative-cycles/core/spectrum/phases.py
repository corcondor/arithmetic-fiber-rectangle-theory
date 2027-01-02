"""Coefficient certificates and finite Fourier laws at 41.
Research questions by Yuta Shibahara (corcondor).
Joint research by Yuta Shibahara and AI. Python 3.10+.
Run with python -B phases.py from core/spectrum. Keep assertions enabled.
"""

from pathlib import Path
from math import comb, factorial
from fractions import Fraction as F
from functools import cache
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")
base = Path(__file__).resolve().parents[1] / "finite"
sys.path[:0] = [str(base / "eleventh"), str(base / "thirteenth")]
from layers import f  # noqa: E402
from reductions import seed  # noqa: E402

p = 41
order = 7
q = p**order


@cache
def ingredients(T, e):
    loss = T + e
    modulus = p ** (loss + order)
    b, k = seed(p, 39 + p * (e + 2 * T), modulus)
    return modulus, b, k


def sample(r, e, T, V, sigma):
    # Returns F_e(T,V) mod p^order by the scaled reversed triangular equation.
    m = r + p * (e + 2 * T)
    assert 0 < m < p * p
    modulus, b, k = ingredients(T, e)
    t = 1 + p * V
    K = [0] + [k[j] * pow(t, j - 1, modulus) % modulus for j in range(1, m + 1)]
    beta = [0] + [b[j] * pow(t, j - 1, modulus) % modulus for j in range(1, m + 1)]
    z = [1]
    pp = [p**j % modulus for j in range(e + 2 * T + 1)]
    for j in range(1, m):
        v = sum(pp[(j - 1) // p - i // p] * z[i] * K[j - i] for i in range(j))
        z.append(v * f(m - j) * pow(j if j % p else j // p, -1, modulus) % modulus)
    v = sum(pp[(m - 1) // p - i // p] * z[i] * beta[m - i] for i in range(m)) % modulus
    assert v % p ** (T + e) == 0
    return v // p ** (T + e) * factorial(T) * pow(sigma, -T, q) % q


def invpoly(i, mod):
    # monomial coefficients of binom(x,i)
    a = [1]
    for k in range(i):
        a = [(x - k * y) * pow(k + 1, -1, mod) % mod for x, y in zip([0] + a, a + [0])]
    return a


def interpolate(values, n):
    # triangular grid T+V <= n
    a = [[0] * (n + 1) for _ in range(n + 1)]
    for i in range(n + 1):
        for j in range(n + 1 - i):
            d = (
                sum(
                    (-1) ** (i + j - u - v) * comb(i, u) * comb(j, v) * values[u, v]
                    for u in range(i + 1)
                    for v in range(j + 1)
                )
                % q
            )
            for u, x in enumerate(invpoly(i, q)):
                for v, y in enumerate(invpoly(j, q)):
                    a[u][v] = (a[u][v] + x * y * d) % q
    return {(i, j): x for i, row in enumerate(a) for j, x in enumerate(row) if x}


def ev(pol, T, V):
    return sum(a * T**i * V**j for (i, j), a in pol.items()) % q


def mul(g, h):
    out = [0] * (len(g) + len(h) - 1)
    for i, v in enumerate(g):
        for j, w in enumerate(h):
            out[i + j] = (out[i + j] + v * w) % q
    return out


def evalat(a, t):
    out = []
    for (i, j), c in a.items():
        v = [0] * j + [c]
        for _ in range(i):
            v = mul(v, t)
        out += [0] * max(0, len(v) - len(out))
        for u, c in enumerate(v):
            out[u] = (out[u] + c) % q
    while out and out[-1] == 0:
        out.pop()
    return out


def root(r, sigma):
    n = 1 + 60 * (order - 1) // 19
    vals = {
        (i, j): sample(r, 1, i, j, sigma)
        for i in range(n + 1)
        for j in range(n + 1 - i)
    }
    poly = interpolate(vals, n)
    print("n", n, "terms", len(poly))
    assert all(i + j <= 1 or v % p == 0 for (i, j), v in poly.items())
    assert all(ev(poly, i, j) == v for (i, j), v in vals.items())
    iv = pow(poly[1, 0], -1, p)
    t = []
    for b in range(order):
        v = evalat(poly, t or [0])
        assert all(c % p**b == 0 for c in v)
        t += [0] * max(0, len(v) - len(t))
        for i, c in enumerate(v):
            t[i] += p**b * (-iv * (c // (p**b)) % p)
        while t and not t[-1]:
            t.pop()
        assert len(t) == b + 2
        print("digits at", r, b, [a // p**b for a in t])
    assert evalat(poly, t) == []
    return t


def check_rows():
    s = root(22, 34)
    t = root(38, 22)
    assert [s[0] % p, t[0] % p, s[1] % p, t[1] % p] == [32, 22, 3, 3]
    print("tau22", s)
    print("tau38", t)
    slopes = []
    for d in range(2, order + 1):
        den = p ** (d - 1)
        assert s[d] % den == t[d] % den == 0
        a = -(t[d] // den) * pow(s[d] // den, -1, q // den) % (q // den)
        assert (t[d] + a * s[d]) % q == 0
        slopes.append(a % p)
        print("cancel degree", d, "u", a, "mod", q // den)
    assert slopes == [19, 20, 2, 13, 30, 34]
    for w in range(p):
        a = 19 + p * w
        phi = [(x + a * y) % q for x, y in zip(t, s)]
        phi[0] = 0
        phi[1] -= 3 * (1 + a) + 5 * p
        assert all(c % p**2 == 0 for c in phi)
        g = [c // p**2 % p for c in phi]
        assert g == [0, 14, (35 + 36 * w) % p, 38, 0, 0, 0, 0]
        x = (-g[2] * pow(3 * g[3], -1, p)) % p
        v = (g[1] + 2 * x * g[2] + 3 * x * x * g[3]) % p
        if w == 0:
            assert (x, v, 265 + p * p * v) == (13, 18, 30523)
    d = (t[4] + 306 * s[4]) // p**3 % p
    assert d == 37
    print("critical x,v,s at u=19:", 13, 18, 30523, "even quartic coefficient", d)
    assert (t[3] + 20 * s[3]) % p**3 == 0
    assert (t[4] + 20 * s[4]) // p**3 % p == 3
    assert (t[5] + 20 * s[5]) // p**4 % p == 36
    assert pow(2, 20, p) == 1 and all(pow(2, i, p) != 1 for i in range(1, 20))


def first_level(max_s):
    # Planar convolution of (x,x^3). For each fixed abscissa the weights
    # at nonzero ordinates have a common sum of squares after summing
    # over all abscissas with the indicated shift.
    w = [[0] * p for _ in range(p)]
    w[0][0] = 1
    ans = [None]
    for s in range(1, max_s + 1):
        w = [
            [sum(w[(x - z) % p][(y - z**3) % p] for z in range(p)) for y in range(p)]
            for x in range(p)
        ]
        a = [
            sum(row[y] * row[(y + d) % p] for row in w for y in range(p))
            for d in range(p)
        ]
        assert len(set(a[1:])) == 1 and sum(a) == p ** (2 * s - 1)
        ans.append(F(a[0] - a[1], p**s))
    return ans


def B(d, A):
    return (
        F(1)
        if A <= 0
        else sum(comb(A + i - 1, i) * F(p - 1, p) ** i for i in range(d)) / p**A
    )


def laws():
    # Check a base level using exact arithmetic and the recurrences thereafter.
    first = first_level(8)
    print("normalized moments at level 1", *map(str, first[1:]))
    assert first[1] == 1 and first[2] == F(2 * p - 1, p)

    @cache
    def N(level):
        if level <= 2:
            return (1, p - 1, p * (p + 1) // 2)[level]
        return (p - 1) * p ** (level - 1) // 2 + p * N(level - 3)

    @cache
    def W(level, s):
        if not level:
            return F(1)
        if level == 1:
            return first[s]
        a = F((p - 1) * comb(2 * s, s), 2 * p)
        return a + (F(1, p) if level == 2 else F(p) ** (s - 2) * W(level - 3, s))

    for ell in range(61):
        assert W(ell, 1) == 1
        assert W(ell, 2) == p**ell * B(2, ell)
        assert W(ell, 2) == 1 + ell * F(p - 1, p)
        if ell <= 6:
            print("level", ell, "support", N(ell), "W2", W(ell, 2), "W3", W(ell, 3))
    assert N(2) == 861 and W(2, 2) * p == 121
    for j, e in enumerate((19, 20, 2, 13, 30)):
        ratio = B(j + 2, 7 - j - 2) / B(j + 1, 7 - j - 1)
        print("level 7 differences", j, "special u", e, "collision ratio", ratio)


if __name__ == "__main__":
    laws()
    check_rows()
    print("Integer checks passed")
