"""Raw free Lie words on the square-free ring vs. labelled endpoint grids.

Here we test the symbol expression before diagonalization, including
the central part of C and all word orders. No floating point arithmetic.
"""
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations
from math import comb, factorial, prod
from pathlib import Path
import sys
import lie

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "momenttransfer"))
from polar import grids


def falling(n, l):
    return prod(n-i for i in range(l))


def splits(indices, k):
    """Unordered set partitions in order of first appearance."""
    groups = []

    def rec(j):
        if len(groups)+len(indices)-j < k:
            return
        if j == len(indices):
            if len(groups) == k:
                yield tuple(map(tuple, groups))
            return
        for g in groups:
            g.append(indices[j])
            yield from rec(j+1)
            g.pop()
        if len(groups) < k:
            groups.append([indices[j]])
            yield from rec(j+1)
            groups.pop()
    yield from rec(0)


@cache
def ground(a):
    if not all(a):
        return 0
    assert sum(a)
    q = grids(a)
    assert not any(q[:-1])
    return q[-1]


def coll(m, c, n):
    k, b = m+1, len(c)
    v = 0
    for t in range(k, b+1):
        for ids in combinations(range(b), t):
            for p in splits(ids, k):
                a = tuple(sorted(sum(c[i] for i in g) for g in p))
                v += (falling(n, b-t) * (-1)**(t-k)
                      * prod(factorial(len(g)-1) for g in p) * ground(a))
    return Q(n*v, falling(n, b))


def direct(m, c, n, words):
    b = len(c)
    s = sum(c)
    indices = range(b)
    local = [sum(c[i] for i in indices if mask >> i & 1)
             for mask in range(1 << b)]
    edges = [[(mask | (1 << i), c[i]) for i in indices if not mask >> i & 1]
             for mask in range(1 << b)]
    catalan = [comb(2*j, j)//(j+1) for j in range(m+1)]

    # Each state (r,I) is scaled by N^(r+|I|), where r is excess degree.
    # Matrix action is on the rightmost letter first.
    @cache
    def state(w):
        if not w:
            return {(0, 0): 1}
        v = state(w[1:])
        out = defaultdict(int)
        if w[0] == "y":                        # C/z = G-S
            for (r, mask), y in v.items():
                out[r, mask] -= s*y
                for target, u in edges[mask]:
                    out[r, target] += n*y*u
        else:                                   # f_epsilon(A)/z
            for j in range(m+1):
                nxt = defaultdict(int)
                for (r, mask), y in v.items():
                    if r+j > m:
                        continue
                    nxt[r, mask] += y*local[mask]
                    for target, u in edges[mask]:
                        nxt[r, target] -= y*u*mask.bit_count()
                v = nxt
                for (r, mask), y in v.items():
                    out[r+j, mask] += catalan[j]*y
        return {k: y for k, y in out.items() if y}

    total = defaultdict(int)
    for w, a in words.items():
        for k, v in state(w).items():
            total[k] += a*v
    assert all(not v for (r, mask), v in total.items() if r < m)
    value = sum(Q(v, n**m*falling(n, mask.bit_count()))
                for (r, mask), v in total.items() if r == m)
    state.cache_clear()
    return value * Q((-1)**m, 2**m)


def charges(m, c, n, words):
    actual = direct(m, c, n, words)
    expected = coll(m, c, n)
    assert actual == expected, (m, n, c, actual, expected)
    print("distinct", m, n, c, actual)
    return actual


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    a = lie.p3(lie.X, lie.Y)
    p = lie.p5(lie.X, lie.Y)
    for m in range(1, 4):
        words = lie.change(p)
        for n in (11, 17):
            for b in range(m, m+3):
                c = tuple([1]*(b-1)+[2])
                distinct = charges(m, c, n, words)
                if b == m+1:
                    assert distinct == Q(n, falling(n, b))*ground(c)
        # Test the inverse partition transform on independent draws.
        n = 13

        @cache
        def val(c):
            return falling(n, len(c))*direct(m, c, n, words)

        for b in range(m, m+3):
            z = Q(0)
            for t in range(b+1):
                for r in range(t+1):
                    for block in splits(tuple(range(t)), r):
                        ids = tuple(sorted(map(len, block)))
                        z += comb(b, t)*(-n)**(b-t)*val(ids)
            expected = n*ground((1,)*b) if b == m+1 else 0
            assert z == expected, (m, b, z, expected)
            print("centred sums", m, b, z)
        val.cache_clear()
        if m < 3:
            p = lie.ihara(a, p)
    print("PASS")


if __name__ == "__main__":
    main()
