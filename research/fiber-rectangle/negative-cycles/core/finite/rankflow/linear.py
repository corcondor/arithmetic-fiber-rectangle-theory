"""Exact checks for the cyclic coefficient, four reductions and ord bound.

Independent of the Airy equation and its linearization.  At shallow depths
use literal deletion on the signed radical series.  At larger depths use
the interval recurrence retaining only the first possible coefficient.
"""
from functools import cache
from math import comb, prod


def val3(a):
    assert a
    t = 0
    while a % 3 == 0:
        a //= 3
        t += 1
    return t


def guess(m):
    r, i = divmod(m, 3)
    double = prod(range(1, 2*r, 2))
    h = ((m+1, -2*(m+1), 2*(1-m*m))[i] * (-6)**(r-1) * double
         if r else 2)
    e = r-1+val3(double) if i < 2 else r+val3(double)+val3(r+1)
    assert val3(h) == e
    return r+(i == 2), h, e, 2*(m+1)+12*e-m-(i != 0)


def intervals(n):
    """H_{a,p}, G_l from the interval proof at minimum cyclic cost.

    G has cost floor(open changes/2), H has cost ceil(open changes/2).
    Endpoint cost in the latter includes the closing edge.  Each split
    with two changes costs one. With equal zero costs it drops out.
    """
    def diff(i, j):
        return (i % 3 == 1) != (j % 3 == 1)

    def coef(i, j, u, v):
        x, y = diff(i, j), diff(u, v)
        if x and y:
            return u+v-i-j
        return x-y

    G = [[0]*3 for _ in range(n+1)]
    G[1] = [1]*3
    for m in range(2, n+1):
        for a in range(3):
            G[m][a] = sum(comb(m-2, i-1)*coef(a, a+i, a+i, a+m)
                          * G[i][a]*G[m-i][(a+i) % 3] for i in range(1, m))

    def seed(m, a):
        return -(2*a+m)*G[m][a % 3] if diff(a, a+m) else 0

    h = [[seed(i, a) for a in range(3)] for i in range(1, n+1)]
    for k in range(1, n):
        new = [[0]*3 for _ in range(n-k)]
        for p, row in enumerate(new):
            f = k+p+1
            for a in range(3):
                e = a+f
                row[a] = h[p+1][a]
                for j in range(p+1):
                    i, l = k+j, p-j+1
                    # H_{1,j} has a translating seed. H_{k,j} with k>=2
                    # is translation invariant modulo the period.
                    other = seed(i, a+l) if k == 1 else h[j][(a+l) % 3]
                    row[a] += comb(p, j)*(
                        h[j][a]*G[l][(a+i) % 3]*coef(a+i, e, a, e)
                        + G[l][a]*other*coef(a, e, a, a+l))
        h = new
        yield h[0][2 if (k+1) % 3 == 1 else 0]


def literal(m, sign, length, modulus=0):
    """Use z=tau/2 to keep integer coefficients for every signed gap."""
    def norm(x):
        return x % modulus if modulus else x

    def sub(x, y):
        return tuple(norm(a-b) for a, b in zip(x, y))

    def mul(x, y):
        a = [0]*length
        for i, b in enumerate(x):
            if b:
                for j, c in enumerate(y[:length-i]):
                    a[i+j] += b*c
        return tuple(map(norm, a))

    @cache
    def root(i):
        # (s_i sqrt(1-4 i z) - 1)/2
        s = sign(i)
        return ((s-1)//2,) + tuple(norm(-s*i**j*(comb(2*j-2, j-1)//j))
                                    for j in range(1, length))

    @cache
    def q(i, j):
        delta = sub(root(i), root(j))
        return mul(delta, delta)

    @cache
    def walk(ids):
        if len(ids) == 2:
            g = q(*ids)
            return mul(g, g)
        parts = []
        for i, a in enumerate(ids):
            u, v = ids[i-1], ids[(i+1) % len(ids)]
            f = sub(q(u, a), q(a, v))
            if any(f):
                parts.append(mul(f, walk(ids[:i]+ids[i+1:])))
        return (tuple(norm(sum(t)) for t in zip(*parts)) if parts
                else (0,)*length)

    out = walk(tuple(range(m+1)))
    walk.cache_clear()
    return out


def first(a):
    return next(i for i, x in enumerate(a) if x)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for m, h in enumerate(intervals(64), 2):
        j, expected, e, upper = guess(m)
        assert h == expected, (m, h, expected)
        if m <= 11 or m % 10 == 0 or m == 64:
            print("depth", m, "order", j, "v3", e, "upper", upper, "lead", h)
    print("minimum-cost interval checks through 64")
    values = (-36, 1728, 144000, 35500032, 4090576896, -37650421776384,
              -187894830012825600)
    for m in range(2, 12):
        j, expected, e, upper = guess(m)
        sign = (lambda i: -1 if i % 3 == (2 if m % 3 == 1 else 1) else 1)
        signed = literal(m, sign, j+1)
        assert first(signed) == j and signed[j] == expected * 2**j
        if m > 8:
            continue
        # Reduce all four full series together. The v3-normalized norm
        # must be nonzero by order 4(k+3e) even if direct reduction vanishes.
        k, bound = m+1, 4*(m+1+3*e)
        series = []
        for mask in range(4):
            def pattern(i):
                return -1 if mask & (1 << (i % 3)) >> 1 else 1
            series.append(literal(m, pattern, bound+1, 3**(e+1)))
        b = min(val3(a) for v in series for a in v if a)
        orders = [first(tuple((a//3**b) % 3 for a in v)) for v in series]
        assert sum(orders) <= bound and b <= e
        assert 2*k+m-1 <= orders[0] <= 2*k+upper
        assert sum(orders[1:]) >= m+(m % 3 != 0)
        principal = literal(m, lambda i: 1, 2*k+m+1)
        assert first(principal) == 2*k+m-1
        assert principal[2*k+m-1] == values[m-2]
        print("four series", m, "content", b, "orders", orders,
              "sum", sum(orders), "<=", bound)
    print("signed series checks through 11")
    print("PASS")


if __name__ == "__main__":
    main()
