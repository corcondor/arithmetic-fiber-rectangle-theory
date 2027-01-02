"""Exact pentagon insertions and perturbative ground-state coefficients.

Run with Python 3.10 or newer. No floating point, libraries or input files.
Cycles are unoriented sets of edges. The three calculations use a common
edge encoding and separately compute subsets, ordered words and eigenvectors.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import comb, factorial, perm


def edge(a, b):
    assert a != b
    i, j = sorted((a, b))
    return 1 << (j * (j - 1) // 2 + i)


def cycle(*vertices):
    assert len(set(vertices)) == len(vertices) >= 3
    return sum(edge(a, b) for a, b in zip(vertices, vertices[1:] + vertices[:1]))


def edges(n, g):
    return [edge(a, b) for a, b in combinations(range(n), 2) if edge(a, b) & g]


def cycles(n, g, j):
    for a, *v in combinations(range(n), j):
        for p in permutations(v):
            if p[0] < p[-1]:
                f = cycle(a, *p)
                if f & g == f:
                    yield f


def span_dimension(vectors):
    pivots = {}
    for f in vectors:
        while f:
            i = f.bit_length()
            if i not in pivots:
                pivots[i] = f
                break
            f ^= pivots[i]
    return len(pivots)


def ground(v, d):
    # Intermediate normalization a_0(g)=1. E(g)=-g sum_P a_P(g).
    a = [{0: Q(1)}]
    energies = [Q()]
    for k in range(1, d + 1):
        energies.append(-sum((a[-1].get(p, Q()) for p in v), Q()))
        num = defaultdict(Q)
        for f, c in a[-1].items():
            for p in v:
                num[p ^ f] += c
        for j in range(1, k):
            if energies[j]:
                for f, c in a[k - j].items():
                    num[f] += energies[j] * c
        assert num[0] == -energies[k]
        a.append({f: c / f.bit_count() for f, c in num.items() if f and c})
    assert energies[1] == energies[3] == 0 and energies[2] == -Q(len(v), 5)
    return a, energies


def diagnostic(n, g, pent, tri):
    es = edges(n, g)
    for k in range(1, 5):
        for pick in combinations(es, k):
            f = sum(pick)
            if all((p & f).bit_count() % 2 == 0 for p in pent):
                signs = {(t & f).bit_count() % 2 for t in tri}
                if len(signs) == 2:
                    show = lambda m: ",".join(f"{a}{b}" for a, b in combinations(range(n), 2)
                                               if edge(a, b) & m)
                    print(" all C5 positive, negative edges", show(f))
                    for bit in (0, 1):
                        t = next(t for t in tri if (t & f).bit_count() % 2 == bit)
                        print(" triangle parity", bit, show(t))
                    return
    raise AssertionError("No small witness found")


def verify(name, n, g, witness=False):
    tri, sq, v = [list(cycles(n, g, j)) for j in (3, 4, 5)]
    m = g.bit_count()
    rank = span_dimension(v)
    print(name, "n", n, "m", m, "rank", rank, "/", m - n + 1,
          "counts", len(tri), len(sq), len(v))
    a, energies = ground(v, 4)
    print(" E2", energies[2], "E4", energies[4])
    if witness:
        diagnostic(n, g, v, tri)
    # Choose unordered sets first. Enumerate orders only at first appearance.
    targets = set(tri + sq)
    for d in (2, 3, 4):
        chosen = defaultdict(list)
        for group in combinations(v, d):
            f = 0
            for p in group:
                f ^= p
            if f in targets:
                chosen[f].append(group)
        freq = Counter()
        for f, subsets in chosen.items():
            leading = Q()
            for group in subsets:
                for order in permutations(group):
                    acc, denom = 0, 1
                    for p in order:
                        acc ^= p
                        denom *= acc.bit_count()
                    assert acc == f and denom
                    leading += Q(1, denom)
            assert all(f not in b for b in a[:d]) and a[d][f] == leading
            if d == 2:
                assert leading == Q(len(subsets), 10)
            freq[len(subsets), leading] += 1
        for (ways, leading), number in sorted(freq.items()):
            print(" d", d, "targets", number, "minimal sets", ways, "amplitude", leading)
        targets -= chosen.keys()
    unreachable = [f for f in targets if span_dimension(v + [f]) > rank]
    assert all(f not in b for f in targets for b in a)
    print(" beyond order 4", len(targets), "unreachable", len(unreachable))
    if not witness and v:
        assert not targets and rank == m - n + 1
    if name == "wheel":
        assert a[4][cycle(0, 1, 2, 3)] > 0 and len(v) == 4
    return rank


def complete(n):
    return (1 << comb(n, 2)) - 1



def complete_coefficients():
    t, q = cycle(0, 1, 2), cycle(0, 1, 2, 3)
    for n in range(5, 9):
        u = n - 3
        b, c, d = [comb(u, k) for k in (2, 3, 4)]
        v = set(cycles(n, complete(n), 5))
        counts = Counter()
        for x, y in combinations(v, 2):
            if t ^ x ^ y in v:
                counts[(x ^ y).bit_count()] += 1
        assert [counts[j] for j in (4, 6, 8)] == [12*b + 108*c + 144*d,
                                                 12*b + 180*c + 216*d, 72*c + 144*d]
        num = 8*b + 120*c + 168*d
        coeff = Q(2, 3)*b + Q(44, 5)*c + 12*d
        assert sum(counts.values()) == 3*num
        assert sum(Q(2*f, 15*j) for j, f in counts.items()) == coeff
        print("triangle K", n, "marked", *(counts[j] for j in (4, 6, 8)),
              "sets", num, "amplitude", coeff)
    for n in range(4, 10):
        row = []
        for j in range(4, n + 1):
            v = set(cycles(n, complete(n), j))
            num = (2*n - j - 3) * perm(n - 4, j - 4)
            assert sum(q ^ f in v for f in v) == 2*num
            if j == n:
                assert num == factorial(n-3)
            row.append(num)
        print("square K", n, "pairs by length", *row)


def odd_tours():
    # Lift a triple on five vertices two vertices at a time.
    t = cycle(0, 1, 2)
    v = set(cycles(5, complete(5), 5))
    tours = next((p, q, p ^ q ^ t) for p, q in combinations(sorted(v), 2) if p ^ q ^ t in v)
    for n in range(5, 32, 2):
        assert tours[0] ^ tours[1] ^ tours[2] == t
        for p in tours:
            assert p & complete(n) == p and p.bit_count() == n
            adj = [{j for j in range(n) if j != i and p & edge(i, j)} for i in range(n)]
            assert all(len(s) == 2 for s in adj)
            seen = {0}
            for _ in range(n):
                seen |= set.union(*(adj[i] for i in seen))
            assert len(seen) == n
        x = n - 1
        neighbors = sorted(i for i in range(x) if any(edge(i, x) & p for p in tours))
        assert len(neighbors) == 3
        marks = dict(zip(neighbors, (x, n, n+1)))
        new = []
        for p in tours:
            a, b = [i for i in neighbors if p & edge(i, x)]
            w, = set(marks.values()) - {marks[a], marks[b]}
            r = p ^ edge(a, x) ^ edge(b, x)
            new.append(r | edge(a, marks[a]) | edge(marks[a], w) | edge(w, marks[b]) | edge(marks[b], b))
        tours = new
    print("odd Hamilton triples verified through order 31")


def main():
    complete_coefficients()
    odd_tours()
    verify("wheel", 5, complete(5) ^ edge(0, 2) ^ edge(1, 3))
    verify("K5", 5, complete(5))
    verify("K6", 6, complete(6))
    verify("K33", 6, sum(edge(i, j) for i in range(3) for j in range(3, 6)))
    verify("two-common", 6, sum(edge(i, j) for i in range(2) for j in range(i + 1, 6))
           | edge(2, 3), True)
    g = 7456593840
    assert all(sum(bool(edge(i, j) & g) for j in range(9) if j != i) == 4 for i in range(9))
    assert verify("nine", 9, g, True) == 8
    print("All exact comparisons passed.")


if __name__ == "__main__":
    main()
