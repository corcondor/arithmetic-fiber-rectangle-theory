"""Cyclic arrangements of K4 blocks. Compare the formulas with an
edge-level group action, and verify the nested-prefix collision count.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import gcd
from orbit_tours import basis, circle, counts, edge, rank, tours, transform


def ring(b):
    n = 4*b
    E = circle(n)
    for k in range(0, n, 4):
        E += [(k, k+2), (k, k+3), (k+1, k+3)]
    H = [h for _, h in tours(n, E)]
    assert len(H) == 1 << b
    assert rank(h ^ H[0] for h in H) == b
    ix = {e: 1 << j for j, e in enumerate(E)}
    perms = []
    for s in (1, -1):
        for t in range(b):
            for mask in range(1 << b):
                g = []
                for i in range(b):
                    a, x, y, c = range(4*((s*i+t) % b), 4*((s*i+t) % b)+4)
                    if s == -1:
                        a, c = c, a
                    if mask >> i & 1:
                        x, y = y, x
                    g.extend((a, x, y, c))
                perms.append((tuple(g), tuple(ix[edge(g[u], g[v])] for u, v in E)))
    assert len(set(perms)) == 2*b*2**b
    return n, E, H, perms


def bracelets(b, r, f, q):
    total = 0
    for t in range(b):
        total += (q*r)**gcd(b, t)
        u = sum((t-i) % b == i for i in range(b))
        v = sum((t-i-1) % b == i for i in range(b))
        total += f**u * r**((b-u)//2) * q**((b+v)//2)
    assert total % (2*b) == 0
    return total//(2*b)


def local(switching):
    # Work separately with a single K4, swapping the terminals or
    # the two inner vertices. In the switching quotient clear a tree.
    E = list(combinations(range(4), 2))
    p = {e: 1 << i for i, e in enumerate(E)}
    swap = [p[edge((0, 2, 1, 3)[a], (0, 2, 1, 3)[b])] for a, b in E]
    turn = [p[edge((3, 1, 2, 0)[a], (3, 1, 2, 0)[b])] for a, b in E]
    D = p[0, 1] | p[0, 2] | p[1, 3] | p[2, 3]

    def norm(x):
        if switching:
            for v in (1, 2, 3):
                if x & p[0, v]:
                    x ^= sum(p[e] for e in E if v in e)
        return x

    def canonical(x):
        return min(norm(x), norm(transform(x, swap)))

    colors = {canonical(x) for x in range(1 << len(E))}
    out = []
    for allowed in (colors, {x for x in colors if not (x & D).bit_count() % 2}):
        out.extend((len(allowed), sum(canonical(transform(x, turn)) == x for x in allowed)))
    return tuple(out)


def prefix(n, E, H, flips):
    # The affine span is entirely made up of tours. Test ranks on it
    # and count how many full star prescriptions can cover a point.
    b = n//4
    C = (1 << n)-1
    assert C in H and len(flips) == len(H)
    V = basis(x ^ C for x in H)
    assert len(V) == b
    stars = [sum(1 << j for j, e in enumerate(E) if i in e) for i in range(n)]
    last = Counter()
    for j in range(1, b+1):
        k = 4*(j-1)+1
        assert rank(v & ((1 << k)-1) for v in V) == j
        assert rank(v & ((1 << (k-1))-1) for v in V) == j-1
        words = {}
        for g, table in flips:
            w = g[:k+1]
            if w not in words:
                a = 0
                for vertex in w[:-1]:
                    a |= stars[vertex]
                words[w] = a, a & transform(C, table)
            if w == tuple(range(k+1)):
                last[g] = j
        assert len(words) == 1 << j
        covered = Counter()
        for a, y in words.values():
            fiber = [t for t in H if t & a == y]
            assert len(fiber) == 1 << (b-j)
            covered.update(fiber)
        assert len(covered) == len(H) and max(covered.values()) <= 2
    assert Fraction(sum(1 << last[g] for g, _ in flips), len(flips)) == 1+Fraction(b, 2)


def run():
    assert local(False) == (40, 16, 24, 16)
    assert local(True) == (6, 4, 4, 4)
    for b in range(3, 8):
        n, E, H, group = ring(b)
        prefix(n, E, H, group[:1 << b])
        row = []
        for switching, palette, mono, fixed, q in ((False, 40, 24, 16, 2), (True, 6, 4, 4, 1)):
            a, c, s = counts(n, E, H, group, switching)
            z = 2 if switching else 1
            assert a == z*bracelets(b, palette, fixed, q)
            assert c == z*bracelets(b, mono, fixed, q)
            assert s == len(H)**2*c
            f, l, p = counts(n, E, H, group[:1 << b], switching)
            assert (f, l, p) == (z*(q*palette)**b, z*(q*mono)**b, len(H)**2*l)
            row.append((a, c, str(Fraction(c, a))))
        print("blocks", b, "tours", len(H), "aut", len(group), "raw and switching", row)
    print("Block colors, dihedral formulas, second moments and prefix counts agree.")


if __name__ == "__main__":
    run()
