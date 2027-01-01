"""Recover the unmodified parity cut from positive-boundary experiments.

The structural calculation treats every symmetric orbit independently.
The finite test uses all the signs of the variable pair and does not
use the Laplace comparison for its direct side.
"""
from fractions import Fraction as Q
from math import comb, prod, factorial as fac
from collections import Counter
from itertools import product
from functools import cache
from hooks import input_poly, orbit, partitions

if not __debug__:
    raise RuntimeError("Assertions are required.")


def coefficients(a):
    """Divide all cuts by 2^h h! D_m. Return on one full-support orbit."""
    k = len(a)
    m, h = k-1, sum(a)
    out = [Q(0)]*(h//2)
    out[0] = -Q(1, k)
    for i in range(k):
        if not a[i] % 2:
            out[a[i]//2] += Q(2, m*k)
        for j in range(k):
            if i != j and not (a[i]+a[j]) % 2:
                out[(a[i]+a[j])//2] -= Q((-1)**a[j], (m-1)*m*k)
    return out


def formal(m):
    h = 4*m+2
    ct = 0
    for a in partitions(h, m+1, 2):
        c = coefficients(a)
        assert sum((h-2*i)*v for i, v in enumerate(c)) == 0
        assert not any(c[m+3:])
        ct += 1
    return ct


def polynomials(m, expected):
    h = 4*m+2
    c = [Q(0)]*(h//2)
    for a, w in input_poly(m).items():
        for i, z in enumerate(coefficients(tuple(t+2 for t in a))):
            c[i] += orbit(a)*z*w
    v = [(h-2*i)*c[i]/h for i in range(1, m+3)]
    recovered = (m+1)*sum(v)*4**(m-1)
    assert recovered == expected == -(m+1)*c[0]*4**(m-1)
    if m >= 3:
        assert (-1)**(m+1)*c[m+2] < 0
    else:
        assert c[3] and not c[4]
    print("m", m, "normalized coefficients", *c[:m+3],
          "triangle sum", sum(v), "L", recovered, flush=True)


def finite(h):
    N = 2**(h-1)+3
    signs = tuple(product((-1, 1), repeat=h))
    spins = [w for w in signs if not sum(w)]
    buckets = tuple(range(-h, h+1, 2))

    @cache
    def paths(left):
        k = sum(left)
        if not k:
            return Q(1)
        val = sum(m*paths(left[:j]+(m-1,)+left[j+1:])
                  for j, m in enumerate(left) if m)/k
        if k == N:
            return val
        r = (N-k)*k
        s = sum(a*b for a, b in zip(left, buckets))
        assert r > s
        return r*val/(r-s)

    def response(extra, v):
        return paths(tuple(extra.get(a, 0)+(a == v)+(a == -v) for a in buckets))

    def dot(s, w):
        return sum(a*b for a, b in zip(s, w))

    for j in range(h//2):
        r = h-2*j
        obs = Q(0)
        for sign in (1, -1):
            cols = [w for w in signs if prod(w[:r]) == sign]+[(-1,)*h]
            assert len(cols) == N-2 and not any(sum(w[i] for w in cols)+1 for i in range(h))
            for s in spins:
                cnt = Counter(dot(s, v) for v in cols)
                for w in signs:
                    obs += sign*prod(w[r:])*response(cnt, dot(s, w))
        obs *= Q((-1)**(h//2), len(spins)*len(signs))
        rhs = Q(0)
        for sign in (1, -1):
            bag = Counter(sum(v) for v in signs if prod(v[:r]) == sign)
            bag[0] += 1
            for w in signs:
                rhs += Q(sign*prod(w[r:]), len(signs))*response(bag, sum(w))
        assert obs == rhs > 0
    print("h", h, "N", N, "positive responses", h//2,
          "path states", paths.cache_info().currsize)
    paths.cache_clear()


def main():
    for h in (4, 6):
        finite(h)
    for m in range(2, 14):
        print("formal depth", m, "orbits", formal(m))
    for m, L in enumerate((-36, 1728, 144000, 35500032, 4090576896,
                            -37650421776384), start=2):
        polynomials(m, L)
    print("PASS")


if __name__ == "__main__":
    main()
