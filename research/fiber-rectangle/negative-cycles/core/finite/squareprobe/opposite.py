"""Opposite marks for all generators, with a check on unshifted deletion.

No use of the half-bracket inside grid(). Python 3.10+, standard library.
"""
from fractions import Fraction as Q
from functools import cache
from itertools import permutations
from math import prod

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def grid(m, a, t):
    """Use marks (t+1,t-1,t,...,t). All are positive, even at cancellation."""
    k = m+1
    C = k*t

    def mul(f, g):
        return tuple(sum(f[i]*g[n-i] for i in range(n+1)) for n in range(k))

    @cache
    def point(j):
        p = [j]
        for n in range(m):
            p.append(sum(p[i]*p[n-i] for i in range(n+1))-C*p[n])
        return tuple(p)

    def sub(x, y):
        return tuple(u-v for u, v in zip(x, y))

    @cache
    def sq(i, j):
        d = sub(point(i), point(j))
        return mul(d, d)

    @cache
    def delete(g):
        if len(g) == 2:
            p = sq(*g)
            for _ in range(a):
                p = mul(p, sq(*g))
            return p
        out = [0]*k
        for j, v in enumerate(g):
            u, w = g[j-1], g[(j+1) % len(g)]
            part = mul(sub(sq(u, v), sq(v, w)), delete(g[:j]+g[j+1:]))
            out = [x+y for x, y in zip(out, part)]
        return tuple(out)

    z = [0]*k
    for i, j in permutations(range(k), 2):
        p = tuple(t*r+(r>i)-(r>j) for r in range(k+1))
        g = sub(delete(p[:-1]), delete(p[1:]))
        z = [x+y for x, y in zip(z, g)]
    delete.cache_clear()
    sq.cache_clear()
    point.cache_clear()
    assert not any(z[:-1])
    return Q(-z[-1], C*(t*t-1)*t**(m-1)*m*4**m*(2*m+a-1))


def direct(m, a):
    """Evaluate at t=0 by extrapolating a degree-u polynomial. One extra node."""
    u = 2*m+2*a-2
    vals = [grid(m, a, t) for t in range(2, u+4)]
    out, sign = Q(0), 1
    for j in range(u+1):
        out += sign*(j+1)*vals[0]  # binom(-2, j)
        vals = [y-x for x, y in zip(vals, vals[1:])]
        sign *= -1
    assert vals == [0]
    return out


def formula(m, a):
    c = prod(a+2*i for i in range(m-1))
    v = prod(Q(2*i+2, 2*i+a) for i in range(1, m-1))
    return Q(c, m)*(4-Q(6, 2*m+a))*(1+(-1)**(m-1)*v)


def derivative(m, a):
    # First derivative at x=-1 via shifted charges, without the beta integral.
    c = 1
    p = {s: 0 for s in range(0, 2*m+1, 2)}
    for i in range(1, m):
        b = 2*i+a-1
        D = 2*i+2*a
        q = {}
        for s in range(0, 2*(m-i), 2):
            U = (D-3)*b+D-1
            q[s] = c*(U+(D-2)*s)-(s+2)*p[s+2]
        p = q
        c *= 2*i+a-2
    return Q((2*m+2*a-1)*c-p[0], m)


if __name__ == "__main__":
    for a in (1, 2, 3, 4, 5, 6, 15, 27):
        for m in range(2, 101):
            value = formula(m, a)
            assert value == derivative(m, a)
            assert (value == 0) == (m == 2 or (m % 2 == 0 and a == 2))
    print("shifted-charge recurrence: 792 exact cases")
    for m, a in [(2, 5), (3, 1), (3, 2), (3, 4), (4, 1), (4, 2), (4, 3),
                 (5, 2), (6, 2), (6, 3), (7, 2)]:
        val = direct(m, a)
        print("depth", m, "a", a, "grid", val, flush=True)
        assert val == formula(m, a)
    print("PASS")
