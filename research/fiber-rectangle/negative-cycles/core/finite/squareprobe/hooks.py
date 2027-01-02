"""Exact reconstruction by centered hook polynomials. Standard library, Python 3.10+.

The input to the checks of the projection is computed from the full ordered
grid for small m, then from the independent half-bracket polarization.
Nothing in the hook calculation uses the equal sum as input.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import comb, factorial as fac, prod
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "momenttransfer"))
from polar import grids, symbol

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


@cache
def partitions(t, k, lo=0):
    if k == 1:
        return ((t,),) if t >= lo else ()
    return tuple((i,)+a for i in range(lo, t//k+1)
                 for a in partitions(t-i, k-1, i))


def orbit(a):
    return fac(len(a))//prod(fac(j) for j in Counter(a).values())


def input_poly(m):
    k = m+1

    @cache
    def point(c):
        # Direct orderings or the unhalved polarization at nonzero marks.
        if c[0] == c[-1]:
            # Avoid the equal-weight entry, even during reconstruction.
            # A difference of order 2m+1 vanishes in the last variable.
            return sum((-1)**(i+1)*comb(2*m+1, i)*point(c[:-1]+(c[-1]+i,))
                       for i in range(1, 2*m+2))
        if m <= 4:
            raw = grids(c)
            assert not any(raw[:-1])
            D = (-1)**k*2**(2*m+1)*m*m*fac(m-1)
            return raw[-1]/(D*prod(x*x for x in c))
        s = sum(x*symbol(tuple((y, 0) for y in c[:i]+c[i+1:]))
                for i, x in enumerate(c))
        return Q(s, sum(c)*prod(c)*fac(m)*2**(m-1))

    def coefficient(a):
        # Total degree 2m means a mixed difference isolates each coefficient.
        return sum((-1)**sum(b)*prod(comb(i, j) for i, j in zip(a, b)) *
                   point(tuple(sorted(y+1 for y in b)))
                   for b in product(*(range(i+1) for i in a)))/prod(map(fac, a))

    pol = {a: coefficient(a) for a in partitions(2*m, k)}
    symbol.cache_clear()
    return pol


def normal(f, k, t):
    # Partial along (1,...,1) of a degree t+1 form, still symmetric.
    g = {}
    for a in partitions(t, k):
        g[a] = sum((a[i]+1)*f[tuple(sorted(
            a[:i]+(a[i]+1,)+a[i+1:]))] for i in range(k))
    return g


def s_times(f, k, t):
    # Multiply a form of degree t-1 by the sum of coordinates.
    g = {}
    for a in partitions(t, k):
        g[a] = sum(f[tuple(sorted(a[:i]+(a[i]-1,)+a[i+1:]))]
                   for i in range(k) if a[i])
    return g


def hooks(pol, k):
    m, u = k-1, 2*k-2
    ell = u+1
    q = s_times(pol, k, ell)
    assert all(not val for a, val in q.items() if min(a))
    derivatives = {u: pol}
    for degree in reversed(range(u)):
        derivatives[degree] = normal(derivatives[degree+1], k, degree)
    values = []
    for r in range(k-1):
        w = k+r
        # Translate P^(u-w) to kX - (sum X)1 by Taylor's formula.
        g = {(0,)*k: Q(0)}
        for t in range(w+1):
            if t:
                g = s_times(g, k, t)
            for a, v in derivatives[t].items():
                g[a] += v*Q((-1)**(w-t)*k**t, fac(w-t))
        assert not any(normal(g, k, w-1).values())
        # The hook has coefficient choose(number of used symbols - 1, r).
        c = sum(v*orbit(a)*prod(map(fac, a))*comb(k-a.count(0)-1, r)
                for a, v in g.items())
        values.append((-1)**k*Q((k-1-r)*c, fac(ell)))
    return values


def main():
    for m, L in enumerate((0, 1, -36, 1728, 144000, 35500032, 4090576896,
                           -37650421776384, -187894830012825600)):
        if m <= 1:
            continue
        p = input_poly(m)
        v = hooks(p, m+1)
        s = sum(c*orbit(a) for a, c in p.items())
        assert sum(v) == s == Q(L, 4**(m-1))
        print("m", m, "hooks", *v, "sum", s, flush=True)
    print("PASS")


if __name__ == "__main__":
    main()
