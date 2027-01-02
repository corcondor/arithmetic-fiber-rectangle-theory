"""Recover the first two moments from the deletion operation on actual grids.

Python 3.10+, standard library only. The half-bracket calculation enters
only as a prediction checked after the direct interpolation. The cyclic
exceptional polynomial is evaluated before expansion in gap monomials.
"""
from fractions import Fraction as Q
from functools import cache
from math import comb, factorial, prod

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def leader(n, a):
    if a:
        return prod(a+2*j for j in range(n-1))
    return 2*prod(2*j-2 for j in range(4, n))


def ratio(n, a, q):
    if n == 1:
        return 0
    if a:
        return n*(n-1)-Q(2*a*(n-1)*(q+1), 2*n+a-4)
    return n*(n-1)-45-Q(45*(q+1), n-2)


def predicted(m, a, mix):
    if not mix:
        C = leader(m, a)
        T = C*ratio(m, a, 0)
    else:
        n = m-4
        b = 2*n+a-1
        delta = 2*n+2*a
        C = 2*leader(n, a)*(b-7)
        T = 2*leader(n, a)*(b*(ratio(n, a, 0)+ratio(4, 0, b+1)+8*n)
                              -7*(ratio(4, 0, 0)+ratio(n, a, 8)+4*delta))
    return C, T-m*C


def grids(m, a, t, mixed):
    """On c=(t,1^m) sum over all m+1 positions, with m! divided out."""
    C = m+t
    stop = m+1
    one, zero = (1,)+(0,)*m, (0,)*stop

    def mul(f, g):
        return tuple(sum(f[j]*g[i-j] for j in range(i+1)) for i in range(stop))

    def sub(f, g):
        return tuple(b-d for b, d in zip(f, g))

    def add(f, g):
        return tuple(b+d for b, d in zip(f, g))

    def power(f, n):
        b = one
        for i in range(n):
            b = mul(b, f)
        return b

    @cache
    def point(j):
        A = [j]
        for n in range(m):
            A.append(sum(A[i]*A[n-i] for i in range(n+1))-C*A[n])
        return tuple(A)

    @cache
    def diff(i, j):
        return sub(point(i), point(j))

    @cache
    def sq(i, j):
        return mul(diff(i, j), diff(i, j))

    @cache
    def term(i, j, k, l):
        u, v = diff(i, j), diff(k, l)
        return mul(mul(u, v), power(sub(sq(k, l), sq(i, j)), 3))

    @cache
    def special(i, j, k):
        u, v = diff(i, j), diff(k, j)
        return mul(mul(u, v), mul(sq(i, k), power(add(u, v), 3)))

    @cache
    def E(I):
        result = zero
        assert len(I) == 5
        for j in range(5):
            i, b, c, d, e = I[j:]+I[:j]
            f = sub(term(e, d, c, b), mul(diff(i, b), special(c, d, e)))
            result = add(result, f)
        return result

    @cache
    def G(I):
        if a and len(I) == 2:
            return power(sq(*I), a+1)
        if not a and len(I) == 5:
            return E(I)
        result = zero
        for j, v in enumerate(I):
            u, w = I[j-1], I[(j+1) % len(I)]
            z = mul(sub(sq(u, v), sq(v, w)), G(I[:j]+I[j+1:]))
            result = add(result, z)
        return result

    def insert(F, H, d, I):
        res = zero
        for j in range(len(I)-1-d):
            u = sub(F(I[j:j+d+1]), F(I[j+1:j+d+2]))
            res = add(res, mul(u, H(I[:j+1]+I[j+d+1:])))
        return res

    def H(I):
        n = m-4
        z = sub(insert(E, G, 4, I), insert(G, E, n, I))
        return add(z, sub(mul(G(I[:n+1]), E(I[n:])), mul(E(I[:5]), G(I[4:]))))

    raw = [zero, zero]
    for j in range(stop):
        y = tuple(i+(t-1)*(i>j) for i in range(stop+1))
        for i, F in enumerate([G, H] if mixed else [G]):
            raw[i] = add(raw[i], sub(F(y[:-1]), F(y[1:])))
    ans = []
    for z in raw[:2 if mixed else 1]:
        assert all(not x for x in z[:-1])
        ans.append(Q(-z[-1], C*t*2**(2*m)*(2*m+a-1)))
    for f in (point, diff, sq, term, special, E, G):
        f.cache_clear()
    return ans


def check(m, a, mixed=True):
    length = 2*m+2*a-2
    # P(t) has degree <= length. One extra value verifies the bound.
    data = [grids(m, a, j, mixed) for j in range(1, length+3)]
    polynomials = []
    for i, v in enumerate(zip(*data)):
        diffs = [v]
        for j in range(length+1):
            w = diffs[-1]
            diffs.append(tuple(y-x for x, y in zip(w, w[1:])))
        assert not diffs[-1][0]
        C = diffs[length][0]/factorial(length)
        sub = diffs[length-1][0]/factorial(length-1)-comb(length+1, 2)*C
        assert (C, sub) == predicted(m, a, i), (m, a, i, C, sub, predicted(m, a, i))
        polynomials.append((C, sub))
        print("m", m, "a", a, "H" if i else "F", "equal", v[0],
              "leading", C, "next", sub, flush=True)
    if mixed:
        (c, d), (e, f) = polynomials
        det = c*f-d*e
        assert bool(det) == bool(a or m != 8)
        print("univariate determinant", det, flush=True)


if __name__ == "__main__":
    for m, a in [(2, 2), (3, 3), (4, 0), (5, 1), (5, 2), (5, 6),
                 (6, 1), (6, 3), (7, 0), (8, 0), (9, 0)]:
        check(m, a, m >= (5 if a else 8))
    print("PASS")
