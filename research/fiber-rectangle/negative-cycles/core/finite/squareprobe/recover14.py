"""Read the rational 14-row certificate and perform a separate grid check.

This script deliberately does not import the construction, the linear
constraint system, the Lie symbol, or any precomputed values of L_m.
Every marked grid has pairwise distinct inputs with nonzero sum.
All computations are rational.
"""
from fractions import Fraction as Q
from functools import cache
from itertools import product, permutations, combinations
from math import comb, factorial as fac, prod
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


@cache
def grid(m, c):
    """Compute Lambda(c.X)^14 / 14! on k=m+1 labels."""
    C, a = sum(c), 7-2*m
    assert len(set(c)) == len(c) == m+1 and C and all(c)
    one = (1,)+(0,)*m

    def mul(x, y):
        return tuple(sum(x[i]*y[j-i] for i in range(j+1)) for j in range(m+1))

    def sub(x, y):
        return tuple(u-v for u, v in zip(x, y))

    @cache
    def root(i):
        x = [i]
        for j in range(m):
            x.append(sum(x[b]*x[j-b] for b in range(j+1))-C*x[j])
        return tuple(x)

    @cache
    def square(i, j):
        x = sub(root(i), root(j))
        return mul(x, x)

    @cache
    def cyclic(I):
        if len(I) == 2:
            r = one
            for _ in range(a+1):
                r = mul(r, square(*I))
            return r
        terms = []
        for j, b in enumerate(I):
            z = sub(square(I[j-1], b), square(b, I[(j+1) % len(I)]))
            terms.append(mul(z, cyclic(I[:j]+I[j+1:])))
        return tuple(map(sum, zip(*terms)))

    v = [0]*(m+1)
    for order in permutations(c):
        I = [0]
        for b in order:
            I.append(I[-1]+b)
        z = sub(cyclic(tuple(I[:-1])), cyclic(tuple(I[1:])))
        v = [x+y for x, y in zip(v, z)]
    assert not any(v[:-1])
    for f in (root, square, cyclic):
        f.cache_clear()
    return Q((-1)**m*prod(c)*v[m], C)


@cache
def at(m, y):
    # Add a constant spectator if the whole tuple would be a single
    # active set with zero total. It dies in the order-14 difference.
    if len(y) == m:
        y = y+(100,)
    c = tuple(sorted(y+(-sum(y),)))
    return sum(grid(m, t) for t in combinations(c, m+1))


@cache
def moment(m, mon):
    # Mixed difference of total order h=14. Starting points are
    # spaced by sixteen so even intermediate nodes have distinct marks.
    assert sum(mon) == 14 and max(mon) <= 14
    result = Q(0)
    for b in product(*(range(j+1) for j in mon)):
        y = tuple(1+16*i+x for i, x in enumerate(b))
        result += (-1)**sum(b)*prod(comb(i, j) for i, j in zip(mon, b))*at(m, y)
    # The factorials in Lambda(X^alpha)/alpha! cancel the mixed difference.
    return result


def outcome(m, law):
    v = Q(0)
    for w, a, t, b in law:
        for c, d, mult in ((a, a, 1), (a, b, 2*t), (b, b, 1)):
            z = tuple(sorted((i+j for i, j in zip(c, d) if i+j), reverse=True))
            v += w*mult*moment(m, z)
    return v


def certificate():
    laws = {}
    for row in Path(__file__).with_name("design14.txt").read_text(
            encoding="utf8").splitlines():
        if row.startswith("sign "):
            sign = int(row.split()[1])
            assert sign in (1, -1) and sign not in laws
            laws[sign] = []
        if "|" in row:
            w, a, t, b = row.split("|")
            a, b = [tuple(map(int, x.split())) for x in (a, b)]
            assert Q(w) > 0 and abs(int(t)) == 1
            assert len(a) == len(b) == 5 and sum(a) == sum(b) == 7
            assert min(*a, *b) >= 0
            laws[sign].append((Q(w), a, int(t), b))
        if row.startswith("T "):
            _, T, _, scale = row.split()
    assert len(laws) == 2 and Q(scale)*Q(T) == Q(1, 4**8)
    for law in laws.values():
        assert len(law) == 9 and sum(row[0] for row in law) < Q(T)
    return laws, Q(scale)


if __name__ == "__main__":
    laws, b = certificate()
    v = {}
    for m in (2, 3):
        for s, law in laws.items():
            v[m, s] = b*outcome(m, law)
        assert v[m, 1] == -v[m, -1] > 0
        print("order", 14+m, "plus", v[m, 1], "minus", v[m, -1],
              "plus / (b*14!)", v[m, 1]/(b*fac(14)), flush=True)
    print("unequal grids", grid.cache_info().currsize)
    ratio = v[3, 1]/v[2, 1]
    L3 = ratio * Q(8*(4**4-18+5), fac(3))
    print("ratio", ratio, "recovered L3", L3)
    assert ratio == Q(16, 3) and L3 == 1728
    print("PASS")
