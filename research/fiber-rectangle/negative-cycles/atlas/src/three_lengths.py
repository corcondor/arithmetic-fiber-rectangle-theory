"""Verify the three-length counterexample independently.

Enumerate all switching classes, find actual graph automorphism generators,
and enumerate the underlying simple cycles. Compare with an independent
description in terms of signed path sums. No external packages.
"""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb, prod
from dimension_two import Graph

if not __debug__:
    raise RuntimeError("Keep assertions enabled")


def ring(P, Q):
    m = len(P)
    assert m == len(Q) >= 3
    g = Graph(2*m)
    for i, (p, q) in enumerate(zip(P, Q)):
        a, b, c = 2*i, 2*i+1, (2*i+2) % (2*m)
        for _ in range(p):
            g.path(a, b, 2)
        for _ in range(q):
            g.path(b, c, 2)
        g.path(a, c, 4)
    return g


def check_orientation(P, Q):
    # A reflected ring exchanges the two bundles inside a module.
    m = len(P)
    word = tuple(zip(P, Q))
    refl = tuple(zip(Q[::-1], P[::-1]))
    assert all(word != word[i:]+word[:i] for i in range(1, m))
    assert all(word != refl[i:]+refl[:i] for i in range(m))


def formulas(P, Q):
    assert min(P) >= 2 and all(q >= 1 and q % 2 for q in Q)
    check_orientation(P, Q)
    m = len(P)
    A = sum(comb(p, 2) for p in P+Q)
    B = sum(p*q for p, q in zip(P, Q))
    C = prod(1+p*q for p, q in zip(P, Q))
    h = Counter()
    for X in product(*(range(-p, p+1, 2) for p in P)):
        u = sum(x*x for x in X)
        for Y in product(*(range(1, q+1, 2) for q in Q)):
            a = (sum(p*p for p in P+Q) - u - sum(y*y for y in Y))//4
            Z = [x*y for x, y in zip(X, Y)]
            b = (B-sum(Z))//2
            z = prod(1+t for t in Z)
            for sign in (-1, 1):
                h[a, b, (C-sign*z)//2] += 1
    assert sum(h.values()) == 2*prod(p+1 for p in P)*prod((q+1)//2 for q in Q)
    return [4, 8, 4*m], (A, B, C), h


def graph_checks():
    checks = [
        ((2, 2, 2), (1, 1, 3)),
        ((2, 2, 2), (1, 3, 3)),
        ((2, 2, 3), (1, 1, 3)),
        ((2, 3, 2), (1, 1, 3)),
        ((3, 3, 3), (1, 1, 3)),
        ((2, 2, 3, 3), (1, 1, 1, 1)),
        ((3, 2, 3, 2), (1, 1, 3, 1)),
        ((3, 3, 2, 2), (1, 1, 3, 1)),
    ]
    classes = cycles = 0
    print("P Q vertices edges degree rank cycles I V M")
    for P, Q in checks:
        g = ring(P, Q)
        L, N, h = formulas(P, Q)
        m, S = len(P), sum(P+Q)
        assert len(g.adj) == 5*m+S and len(g.edges) == 4*m+2*S
        assert (L, N, h) == g.direct(dimension=3)
        rank = len(g.edges) - len(g.adj) + 1
        classes += 2**rank
        cycles += sum(N)
        print(P, Q, len(g.adj), len(g.edges), max(map(len, g.adj)),
              rank, N, sum(h.values()), len(h), max(h.values()))
    print("raw switching classes", classes, "cycles across graphs", cycles)


def parity_groups():
    # Exact slot assignment once the pairs (X_i,Y_i) have been recovered.
    # Distinct artificial IDs for X_i are used, preserving their parities.
    for s in range(2, 8):
        q = (s, s*s)
        for colors in ((0, 0), (1, 1), (1, 0), (0, 1)):
            hist = Counter()
            for i in range(q[0]):
                for j in range(q[1]):
                    hist[2 if colors[0] == colors[1] and j < q[0] else 1] += 1
            denom = prod(q)
            ratio = sum(Fraction(v, k*denom) for k, v in hist.items())
            single = Fraction(hist[1], denom)
            lam = Fraction(1, s) if colors[0] == colors[1] else 0
            assert ratio == 1-lam/2 and single == 1-lam
    print("assignment checks 24")


if __name__ == "__main__":
    graph_checks()
    parity_groups()
    print("PASS")
