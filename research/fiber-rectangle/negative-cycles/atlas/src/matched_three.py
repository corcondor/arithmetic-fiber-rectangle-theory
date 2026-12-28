"""Equal degree sequence and equal cycle totals in dimension three.

Read the automorphism generators and simple cycles from the actual graph,
not from the matching parameters. For each orbit representative count
negative cycles using an edge by cycle incidence bitset. A separate
calculation from the parameters has to match every vector's multiplicity.
"""
from collections import Counter
from itertools import product
from math import prod
from three_lengths import formulas
from dimension_two import Graph

if not __debug__:
    raise RuntimeError("Keep assertions enabled")


def make(P, Q):
    m = len(P)
    g = Graph(m)
    # Store an edge from each of the internally disjoint paths.
    bundles = []
    z = []
    for i, (p, q) in enumerate(zip(P, Q)):
        a, b = i, (i+1) % m
        u, v, w, x = (g.vertex() for _ in range(4))
        g.path(a, u, 2)
        g.path(v, w, 2)
        g.path(x, b, 2)
        edge_X, edge_Y = [], []
        for _ in range(p):
            edge_X.append(len(g.edges))
            g.path(u, v, 2)
        for _ in range(q):
            edge_Y.append(len(g.edges))
            g.path(w, x, 2)
        bundles.append((edge_X, edge_Y))
        z.append(len(g.edges))
        g.path(a, b, 10)
    return g, bundles, z[0]


def direct(P, Q):
    m = len(P)
    g, bundles, special = make(P, Q)
    g.check()
    # All repeated two-edge paths can be permuted. Are there any other
    # automorphisms? The generators must fix every non-twin point.
    nb = [frozenset(U) for U in g.adj]
    moved = set()
    count = 0
    for perm in g.generators():
        count += 1
        for i, j in enumerate(perm):
            if i != j:
                assert nb[i] == nb[j] and len(nb[i]) == 2
                moved.add(nb[i])
    assert len(moved) == sum(u > 1 for u in P+Q)
    cycles = g.cycles()
    sizes = Counter(c.bit_count() for c in cycles)
    lengths = tuple(sorted(sizes))
    assert lengths == (4, 20, 10*m)
    inc = {j: [0]*len(g.edges) for j in lengths}
    idx = Counter()
    for cycle in cycles:
        j = cycle.bit_count()
        v = 1 << idx[j]
        idx[j] += 1
        while cycle:
            e = cycle & -cycle
            inc[j][e.bit_length()-1] |= v
            cycle ^= e
    # The q bundle has an odd number of paths. Root it so its sum is positive.
    # These canonical signings are evaluated on the original graph.
    def bundle_states(A, B):
        for i in range(len(A)+1):
            for j in range(1+len(B)//2):
                yield A[:i] + B[:j]

    hist = Counter()
    for row in product(*(bundle_states(A, B) for A, B in bundles)):
        masks = {j: 0 for j in lengths}
        for negatives in row:
            for e in negatives:
                for j in lengths:
                    masks[j] ^= inc[j][e]
        hist[tuple(masks[j].bit_count() for j in lengths)] += 1
        hist[tuple((masks[j] ^ inc[j][special]).bit_count() for j in lengths)] += 1
    N = tuple(sizes[j] for j in lengths)
    _, N2, formula = formulas(P, Q)
    assert N == N2 and formula == hist
    V, E = len(g.adj), len(g.edges)
    assert (V, E) == (sum(P+Q)+17*m, 2*sum(P+Q)+16*m)
    d = Counter(map(len, g.adj))
    I = sum(hist.values())
    assert I == 2*prod(p+1 for p in P)*prod((q+1)//2 for q in Q)
    print("P Q", P, Q)
    print("vertices edges rank degree_counts generators", V, E, E-V+1, sorted(d.items()), count)
    print("lengths totals", lengths, N)
    h = Counter(hist.values())
    print("I V single M", I, len(hist), h[1], max(h))
    print("hist", sorted(h.items()))
    return (V, E, d, lengths, N, I), len(hist)


if __name__ == "__main__":
    for extra in (False, True):
        P = (2, 6, 10) + (2,)*extra
        row1 = direct(P, (3, 5, 1)+(3,)*extra)
        row2 = direct(P, (5, 1, 3)+(3,)*extra)
        assert row1[0] == row2[0] and row1[1] != row2[1]
    print("PASS")
