"""Exact checks via the ordered deletion grids. Python 3.10+, no external packages.

For the small depths we do not use the leading-symbol recursion to recover
the coefficients. Positive integer marks and multivariate finite differences
determine the whole homogeneous polynomial. All reported fractions are exact.
"""
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import comb, factorial as fac, prod
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "momenttransfer"))
from polar import grids

if not __debug__:
    raise RuntimeError("Assertions must be enabled.")


def compositions(total, length, minimum=0):
    if length == 1:
        if total >= minimum:
            yield (total,)
        return
    for a in range(minimum, total // length + 1):
        for rest in compositions(total-a, length-1, a):
            yield (a,)+rest


def product_factors(a):
    return prod(fac(v) for v in a)


def df(m):
    return prod(range(1, 2*m-2, 2))


def mixed_constant(m):
    return (2*m**3-3*m*m+2*m-4)*df(m-1)


def edge(m):
    """Rising-factorial solution of (8) in kernel.md."""
    row = []
    for n in range(1, m):
        new = [df(n)*(12*n+2-8*4**n)]+[0]*(n-1)
        for j, b in enumerate(row):
            new[j] += 8*(n-1-j)*b
            new[j+1] += 6*b
        assert all(x < 0 for x in new)
        row = new
    return Q(2*df(m) + sum(fac(j)*b for j, b in enumerate(row)), 2*m)


def run(m, expected):
    k, d = m+1, 2*m+1
    h, sign = 2*d, (-1)**(m+1)
    D = 2**(2*m+1)*m*m*fac(m-1)

    @cache
    def at(c):
        raw = grids(c)
        assert all(not r for r in raw[:-1])
        return raw[-1]/(sign*D*prod(x*x for x in c))

    @cache
    def coeff(a):
        assert len(a) == k and sum(a) == 2*m and min(a) >= 0
        # Total order 2m selects just c^a in the homogeneous polynomial.
        z = 0
        for b in product(*(range(x+1) for x in a)):
            factor = (-1)**sum(b)*prod(comb(x, y) for x, y in zip(a, b))
            z += factor*at(tuple(sorted(y+1 for y in b)))
        return z / product_factors(a)

    # A second calculation of the normalized two-label specialization.
    line = [coeff(tuple(sorted((j, 2*m-j)+(0,)*(k-2)))) for j in range(2*m+1)]
    assert line[0] == line[-1] == df(m) and line == line[::-1]
    assert sum(line) == edge(m)
    assert (2*m+2)*line[0]+m*line[1] == mixed_constant(m)
    assert at((1,)*k) == Q(expected, 4**(m-1))

    # Interpolate all distinct coefficient orbits when forming the Gram matrix.
    partition_count = 0
    for a in compositions(2*m, k):
        p = coeff(a)
        w = p*prod((i+1)*(i+2) for i in a)
        # Independent Beta integrations using the difference of two primitives.
        assert w*prod(Q(1, i+1)-Q(1, i+2) for i in a) == p
        partition_count += 1

    def moment(a):
        if min(a) < 2:
            return Q(0)
        return sign*D*product_factors(a)*coeff(tuple(sorted(x-2 for x in a)))

    def pair_sum(groups):
        def rec(i, labels):
            if i == len(groups):
                return moment(labels) if len(labels) == k else 0
            r = groups[i]
            return sum((-1)**j*comb(r, j)*rec(i+1, labels+tuple(x for x in (j, r-j) if x))
                       for j in range(r+1) if min(j, r-j) != 1)
        return rec(0, ())

    antipodal = sum((-1)**j*b for j, b in enumerate(line))
    expect = (Q(df(m)*(4*m-1), m*(2*m+1))
              *(2+(-1)**(m-1)*Q(4**(m-1), comb(2*m-2, m-1))))
    assert antipodal == expect
    print("antipodal", antipodal)
    for b in range((k+1)//2, k+1):
        if b == k:
            groups = [2*m+2]+[2]*m
            answer = 2**k*moment((2*m+2,)+(2,)*m)
        elif m == 2:
            groups = [6, 4]
            assert pair_sum([8, 2]) == 0
            answer = -18*sign*D*fac(6)*fac(4)
        else:
            j, l = k-b, 2*b-k
            groups = [2*m+4]+[4]*(j-1)+[2]*l
            answer = 2**l*6**(j-1)*sign*D*fac(2*m+4)*2**(k-2)*antipodal
        assert sum(groups) == h and len(groups) == b
        assert pair_sum(groups) == answer != 0
        print("pairs", *groups, "cut", answer)
        if b < k:
            assert answer > 0

    def normalized_cross(c, i):
        # Direct multinomial contraction with X_i^d. Use all surviving terms.
        r = Q(0)
        for j in range(k):
            a = tuple(2*int(l != i)+int(l == j) for l in range(k))
            b = tuple(x+d*int(l == i) for l, x in enumerate(a))
            r += Q(fac(d), product_factors(a))*moment(b)*prod(
                u**x for x, u in zip(a, c))
        return r/(sign*D*fac(d)**2)

    r = mixed_constant(m)
    diagonal, off = (d+1)*df(m), line[1]
    assert diagonal-off > 0 and diagonal+m*off == r
    marks = [(1,)*k, tuple(range(1, k+1)), tuple((-1)**i*(i+1) for i in range(k))]
    for c in marks:
        h0 = sum(x**(d-2) for x in c)
        weights = [(x**(d-2)-off*h0/r)/(diagonal-off) for x in c]
        a = [normalized_cross(c, i) for i in range(k)]
        for i, v in enumerate(a):
            assert v*c[i]**2 == prod(x*x for x in c)*(
                (diagonal-off)*c[i]+off*sum(c))
        assert sum(x*x*t*v for x, t, v in zip(c, weights, a)) == (
            prod(x*x for x in c)*sum(x**(2*m) for x in c))
        # Sample the actual polynomial away from the interpolation simplex.
        # At c=(1,...,1) also count its monomial orbits combinatorially.
        if c == (1,)*k:
            val = sum(coeff(a)*fac(k)/prod(fac(a.count(x)) for x in set(a))
                      for a in compositions(2*m, k))
            assert at(c) == val
        else:
            def value(total, cs, a=()):
                if len(cs) == 1:
                    return coeff(tuple(sorted(a+(total,))))*cs[0]**total
                return sum(cs[0]**i*value(total-i, cs[1:], a+(i,))
                           for i in range(total+1))
            assert at(c) == value(2*m, c)

    print("m", m, "orbits", partition_count, "grids", at.cache_info().misses,
          "axes", line[0], sum(line), "a", at((1,)*k), "cross", r)
    if m > 4:
        return

    tri = sorted(product(range(3), repeat=m), key=lambda a: (sum(a), a))
    N = len(tri)
    H = []
    for a in tri:
        row = []
        for b in tri:
            tail = tuple(x+y for x, y in zip(a, b))
            row.append(moment((h-sum(tail),)+tail))
        H.append(row)

    A = sign*2**(2*m+2)*m*m*fac(2*m-2)*fac(2*m+2)
    assert all(H[N-1-i][j] == (A if i == j else 0)
               for i in range(N) for j in range(i+1))
    # Symmetric rational block elimination, with 1x1 and 2x2 pivots.
    det, pos, neg = Q(1), 0, 0
    while H:
        if H[0][0]:
            p = H[0][0]
            det *= p
            pos += int(p > 0)
            neg += int(p < 0)
            H = [[x-u[0]*v/p for x, v in zip(u[1:], H[0][1:])] for u in H[1:]]
        else:
            j = next(j for j, v in enumerate(H[0]) if v)
            H[1], H[j] = H[j], H[1]
            for row in H:
                row[1], row[j] = row[j], row[1]
            p, q = H[0][1], H[1][1]
            det *= -p*p
            pos += 1
            neg += 1
            H = [[x + q*u[0]*v/(p*p) - (u[1]*v+u[0]*w)/p
                  for x, v, w in zip(u[2:], H[0][2:], H[1][2:])] for u in H[2:]]
    assert (pos, neg) == ((N+sign)//2, (N-sign)//2)
    assert det == (-1)**((N-1)//2)*A**N
    print("block", N, "inertia", pos, neg, "determinant exact")


if __name__ == "__main__":
    for m, L in enumerate((0, 1, -36, 1728, 144000, 35500032)):
        if m >= 2:
            run(m, L)
    print("PASS")
