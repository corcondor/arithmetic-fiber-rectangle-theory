"""Algebraic checks for sections 28.4g onward; Python 3.10+ standard library.

This tests identities and degenerate cases, not the invoked incidence
or lattice-point theorems. Scaled coordinates remove square roots.
"""
from collections import Counter, defaultdict
from itertools import product, permutations
from math import prod, isqrt
from functools import lru_cache

if not __debug__:
    raise SystemExit("Run without -O")


def squares(a):
    return tuple(x*x for x in a)


def minus(x, y):
    return tuple(a-b for a, b in zip(x, y))


def plus(x, y):
    return tuple(a+b for a, b in zip(x, y))


def two(z):
    a, b, c = z
    return a*b+a*c+b*c


@lru_cache(None)
def centered(a):
    x = squares(a)
    return tuple(3*b-sum(x) for b in x)


@lru_cache(None)
def S(a):
    return sum(squares(a))


def J(x):
    a, b, c = x
    return (c-b, a-c, b-a)


def det(x, y):
    return x[0]*y[1]-x[1]*y[0]


def N(t, u):
    k = S(minus(centered(t), centered(u)))
    assert k % 6 == 0
    return k//6


@lru_cache(None)
def line(t, r):
    x, y = centered(t), centered(r)
    a, b = plus(x, y), J(minus(x, y))
    assert tuple(3*i-j for i, j in zip(a, J(b))) == tuple(6*i for i in x)
    return a, b


def classify(t, r, u, y):
    a, b = line(t, r)
    c, d = line(u, y)
    z = det(minus(a, c), minus(b, d))
    assert z == 6*(N(t, u)-N(r, y))
    if z:
        return "skew"
    if b != d:
        return "intersection"
    return "coincident" if a == c else "parallel"


def quartic(t, r):
    delta = S(t)-S(r)
    tau = prod(t)-prod(r)
    f = prod(S(t)+x for x in centered(t))
    g = prod(S(t)-delta+x for x in centered(r))
    assert f == 27*prod(t)**2 and g == 27*prod(r)**2
    assert (f-g+27*tau**2)**2 == 108*tau**2*f


def secant(t, r, u, y):
    delta = S(t)-S(r)
    tau = prod(t)-prod(r)
    a, b, v = u
    assert prod(y) == a*b*v+tau and S(y) == v*v+a*a+b*b+delta
    L = tuple(3*z for z in minus(squares(t), squares(u)))
    R = tuple(3*z+2*delta for z in minus(squares(r), squares(y)))
    assert sum(L) == sum(R)
    assert two(L) == two(R)
    # On a component where y_i is constant, one of the two divisors is nonzero.
    for i in range(3):
        c = y[i]
        s, d = y[(i+1)%3], y[(i+2)%3]
        q = c*c*(a*a+b*b+delta-c*c)-a*a*b*b
        for sig in (-1, 1):
            assert (c*(s+sig*d))**2-(c*v+sig*a*b)**2 == q+2*sig*c*tau
        assert c and tau and not (q == 0 == 2*c*tau)
        # 9 times the two radicands at a pole of y_i.
        E = 9*(t[2]**2-r[i]**2)+3*delta
        rhs = 9*sum(r[k]**2 for k in range(3) if k != i)+12*delta
        assert E == rhs-9*(t[0]**2+t[1]**2)


def samples():
    graph = defaultdict(list)
    D = [(*a, sign*c) for a in product(range(1, 6), repeat=2)
         for c in range(1, 6) for sign in (-1, 1)]
    for t, u in product(D, repeat=2):
        graph[S(t)+S(u), prod(t)+prod(u), N(t, u)].append((t, u))
    print("pairs", len(D)**2, "distinct (A,B,N)", len(graph))
    stats = Counter()
    for block in graph.values():
        for i, (t, u) in enumerate(block):
            for r, y in block[:i]:
                if prod(t) == prod(r):
                    continue
                stat = classify(t, r, u, y)
                assert stat != "skew"
                stats[stat] += 1
                quartic(t, r)
                secant(t, r, u, y)
                if sorted([prod(t), prod(u)]) != sorted([prod(r), prod(y)]):
                    stats["different split"] += 1
    for t, r in zip(D, D[::-1]):
        for u, y in zip(D, D[20:]):
            if classify(t, r, u, y) == "skew":
                stats["skew tests"] += 1
    assert all(stats[c] for c in ("parallel", "intersection", "coincident", "skew tests", "different split"))
    print(sorted(stats.items()))


def radicands():
    def square(q):
        return q >= 0 and isqrt(q)**2 == q
    # Equal-area leading terms, and the obstruction to choosing a coordinate.
    D = list(product(range(1, 9), repeat=3))
    counts = Counter()
    for t, r in product(D, repeat=2):
        p = S(t)-S(r)
        ok = [k for k in range(3) if all(3*(t[k]**2-a*a)+p for a in r)]
        if len(set(t)) == 3 and not ok:
            assert sorted(t) == sorted(r) and p == 0
            counts["permutations"] += 1
    for n in (12, 24, 48, 96):
        bad = 0
        for a, b in product(range(1, n+1), repeat=2):
            for e in (-36, 27, 48):
                x = (3*(a+b))**2+e
                y = (3*(a-b))**2+e
                if square(x) or square(y) or square(x*y):
                    bad += 1
        print("n, exceptional radicands, all", n, bad, 3*n*n)
    print("all-coordinate obstruction", counts["permutations"])


if __name__ == "__main__":
    samples()
    radicands()
    print("PASS")
