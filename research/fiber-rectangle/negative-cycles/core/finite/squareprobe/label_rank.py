"""Ranks from actual evaluations on the sum-zero plane, standard library.

Coordinates are ordinary monomial symmetric polynomials. The predicted
ranks are computed separately from the elementary-symmetric basis in
labels.md. A full-rank minor mod p is a rigorous lower bound in Q.
"""
from collections import Counter
from functools import cache
from math import factorial, isqrt, prod
from random import Random

if not __debug__:
    raise RuntimeError("Assertions are required.")


@cache
def parts(h, bound, low=2):
    if not h:
        return ((),)
    return tuple((i,)+tail for i in range(low, min(h, bound)+1)
                 for tail in parts(h-i, i, low))


def basis(h, start):
    for k in range(start, h//2+1):
        u = h-2*k
        for j in range(u+1):
            for z in parts(u-j, k):
                yield (k, j, z)


def unsigned_monomials(c, exponents, p):
    @cache
    def entry(r, a):
        if not a:
            return 1
        if len(a) > r:
            return 0
        # Omit the last variable or give it each DISTINCT positive part.
        s = entry(r-1, a)
        for i, b in enumerate(a):
            if i and b == a[i-1]:
                continue
            s += pow(c[r-1], b, p)*entry(r-1, a[:i]+a[i+1:])
        return s % p
    row = [entry(len(c), a) for a in exponents]
    entry.cache_clear()
    return row


def mixed_rows(h, exponents):
    index = {a: i for i, a in enumerate(exponents)}
    for k in sorted(set(map(len, exponents))):
        u = h-2*k
        for b in parts(u+1, u+1, 1):
            if len(b) != k:
                continue
            eq = [0]*len(index)
            for i in range(k):
                a = tuple(sorted((2+x-int(i == j) for j, x in enumerate(b)), reverse=True))
                eq[index[a]] += 1
            yield eq


def elim(rows, p):
    pivots = {}
    for v in rows:
        t = list(v)
        for i in range(len(t)):
            if not t[i]:
                continue
            if i not in pivots:
                b = pow(t[i], -1, p)
                pivots[i] = [x*b % p for x in t]
                break
            v0 = pivots[i]
            a = t[i]
            for j in range(i, len(t)):
                t[j] = (t[j]-a*v0[j]) % p
    return len(pivots)


def obstruction(h, k, c):
    # Coefficients of (-1)^u u! [z^u] in (2), phi=1.
    u = h-2*k
    e = {(0, 0): 1}
    for x in c:
        new = Counter(e)
        for (r, j), v in e.items():
            new[r+1, j] += x*x*v
            new[r, j+1] += x*v
        e = new
    return sum((-1)**j*prod(range(u-j+1, u+1))*sum(c)**(u-j) *
               e[k, j] for j in range(u+1))


def check(h, p):
    gen = Random(37*h+p)
    cols = [a for a in parts(h, h) if len(a) >= 3]
    b = list(basis(h, 3))
    assert len(b) == len(cols)
    top = h//4+1
    sub = [i for i, a in enumerate(cols) if len(a) <= top]
    lie = [cols[i] for i in sub]
    constraints = list(mixed_rows(h, lie))
    base = elim(constraints, p)
    rk, extra = [], []
    for n in range(3, h-2):
        expected = sum(k+j <= n for k, j, _ in b)
        table = []
        for _ in range(expected+3):
            c = [gen.randrange(1, p) for _ in range(n-1)]
            c += [-sum(c)]
            table.append(unsigned_monomials(c, cols, p))
        observed = elim(table, p)
        assert observed == expected
        rk.append(observed)
        joined = constraints+[[r[i] for i in sub] for r in table]
        mixed = elim(joined, p)
        extra.append(mixed-base)
        if n >= 2*(top-1):
            assert mixed == len(lie)
    assert rk[-2]+1 == rk[-1] == len(cols)
    print("h", h, "formal ranks n=3..%d" % (h-3), *rk)
    print("mixed rows, k=3..%d" % top, "observed ranks", *extra,
          "dimension mod p", len(lie)-base)
    for k in range(3, h//2+1):
        c = list(range(1, k+1))
        assert obstruction(h, k, c) == prod(c)**2 * sum(c)**(h-2*k)
        n = h-k-1
        c = list(range(1, n))
        assert not obstruction(h, k, c+[-sum(c)])
        n += 1
        c = list(range(1, n))
        point = c+[-sum(c)]
        # At h-k, expression (2) is u! * prod(c_i) * e_k(c).
        elementary = [1]+[0]*k
        for x in point:
            for i in reversed(range(1, k+1)):
                elementary[i] += x*elementary[i-1]
        actual = obstruction(h, k, point)
        assert actual == factorial(h-2*k)*prod(point)*elementary[k] != 0


def main():
    p = 1000003
    assert all(p % i for i in range(2, isqrt(p)+1))
    for h in range(8, 19, 2):
        check(h, p)
    print("PASS")


if __name__ == "__main__":
    main()
