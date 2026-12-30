"""Exact tests for rgrid.md. Use Python 3.10+ beside grid.py."""
from fractions import Fraction as Q
from itertools import combinations
from math import prod
from grid import evaluate, extract, index, interpolate, jac, labels


def R(x):
    return (x-1)*(x-3)*(x-4)


def radical(u, S):
    return prod(u-i for i in S)


def ell_counts(p, polynomial, infinity):
    return infinity+sum((y*y-polynomial(u)) % p == 0 for y in range(p) for u in range(p))


def main():
    if not __debug__:
        raise ValueError("Use assertions")
    for w in range(5, 11):
        u = Q(w)
        # Degree <= 4 after clearing denominators.
        for t, S in ((u, (0, 2, 3, 4)), (4-u, (0, 1, 2, 4))):
            assert t**4*R(7-12/t) == 72*radical(u, S)
        assert radical(u, (0, 1, 3, 4)) == u*R(u)
        t = 2*u/(3-u)
        assert (3-u)**4*t*(t-1)*(t-4) == -36*radical(u, (0, 1, 2, 3))
        assert (u-2)**2*radical(u, (0, 1, 3, 4)) == radical((u-2)**2, (0, 1, 4))
    print("two R twists, S, and two auxiliary maps verified")
    for S in combinations(range(5), 4):
        print("j", S, jac(S))
    assert jac((0, 1, 3, 4)) == Q(1556068, 81)
    assert jac((0, 2, 3, 4)) == jac((0, 1, 2, 4)) == Q(21952, 9)
    # The common branching factor z_0 z_4 is fixed over Q(x).
    samples = [evaluate(3, i) for i in range(5)]
    parts = {}
    print("S in Phi, coefficients ascending, [x^2] in x basis, two u characters")
    for mask in range(16):
        if mask.bit_count() % 2:
            continue
        S = labels(mask)
        c = interpolate([row.get(mask, 0) for row in samples])
        values = extract(3, S, c)
        # values are coefficients of x^4 c(u(x)) z_S = x^8 times its term in F_3.
        v = values[10]
        a = 16**4*values[2]
        parts[S] = (v+a)/2
        T = labels(mask ^ index((0, 4)))
        parts[T] = (v-a)/2
        print(S, c, v, S, parts[S], T, parts[T])
    assert parts[0, 1, 2, 4] == 0
    assert parts[0, 1, 3, 4] == 877312
    assert parts[0, 2, 3, 4] == -809614
    assert sum(parts.values()) == 1728
    assert len(parts) == 16
    print("S plus the R twists", parts[0, 1, 3, 4]+parts[0, 2, 3, 4]+parts[0, 1, 2, 4])
    print("quartics", sum(v for s, v in parts.items() if len(s) == 4))
    print("remaining", sum(v for s, v in parts.items() if len(s) != 4))
    print("total", sum(parts.values()))
    assert ell_counts(5, R, 1) == 4
    assert all(ell_counts(5, lambda u: radical(u, S), 2) == 8
               for S in combinations(range(5), 4))
    print("points mod 5 on R and each quartic", 4, 8)
    a = ell_counts(7, R, 1)
    b = ell_counts(7, lambda u: u*R(u), 2)
    assert (a, b) == (12, 8)
    print("points mod 7 on R and S", a, b)


if __name__ == "__main__":
    main()
