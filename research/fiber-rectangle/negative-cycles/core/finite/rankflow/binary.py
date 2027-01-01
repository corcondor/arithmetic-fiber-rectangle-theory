"""Test the two expansions via the same integral power series.

Calculate with integer polynomial convolution and no analytic
continuation or interval formula. No division by an even integer.
"""
from functools import cache
from math import comb
from alternating import tangent


def valuation(n):
    assert n
    return (n & -n).bit_length()-1


def series(m, count, precision):
    # Kronecker substitution. Each lane holds the full unmasked convolution
    # of two polynomials of length count with precision-bit coefficients.
    radix = 2*precision+count.bit_length()+1
    modulo = 1 << precision
    low = modulo-1
    lanes = sum(1 << (radix*i) for i in range(count))
    mask = low*lanes
    bias = modulo*lanes

    def sq(u):
        return u*u & mask

    def diff(u, v):
        return (u+bias-v) & mask

    def root(i):
        # d = Y_i/R obeys d = i(1-R)+R*d^2.
        d = i
        for _ in range(count-1):
            d = (i+(diff(sq(d), i) << radix)) & mask
        return d

    roots = list(map(root, range(m+1)))
    q = [[sq(diff(x, y)) for y in roots] for x in roots]

    @cache
    def deletion(indices):
        if len(indices) == 2:
            return sq(q[indices[0]][indices[1]])
        z = 0
        for i, j in enumerate(indices):
            l, r = indices[i-1], indices[(i+1) % len(indices)]
            a = diff(q[l][j], q[j][r])
            z = (z+(a*deletion(indices[:i]+indices[i+1:]) & mask)) & mask
        return z

    z = deletion(tuple(range(m+1)))
    deletion.cache_clear()
    return [(z >> (radix*i)) & low for i in range(count)]


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    L = [0, 1, -36, 1728, 144000, 35500032, 4090576896,
         -37650421776384, -187894830012825600, -934900909442334720000,
         -5406335728185456501719040]
    for m, a in enumerate(tangent(12), 2):
        e = 3*m-3-valuation(m)
        assert valuation(a) == e
        # Test extra terms past the degree predicted by (5).
        p = e+8
        count = 2*p+5
        f = series(m, count, p)
        assert f[:m-1] == [0]*(m-1)
        assert f[m-1]
        if m < len(L):
            assert (f[m-1]-L[m]) % (1 << p) == 0
        gamma = m-1+int(m >= 3)
        assert all(c == 0 or valuation(c) >= (j+1)//2+gamma
                   for j, c in enumerate(f))
        degree = max(j for j, c in enumerate(f) if c % (1 << (e+1)))
        assert degree <= 2*(e-gamma)
        for k in range(m+2):
            # At the other end expand in (1-R), **not** in R-1.
            at_one = (-1)**k*sum(comb(j, k)*c for j, c in enumerate(f))
            if k <= m-1:
                assert (at_one-(a if k == m-1 else 0)) % (1 << p) == 0
        print("depth", m, "v2 at 0,1", valuation(f[m-1]), e,
              "degree", degree, "<=", 2*(e-gamma),
              "first moment <=", 3*m+3+2*(e-gamma)-(m-1))
    print("PASS")


if __name__ == "__main__":
    main()
