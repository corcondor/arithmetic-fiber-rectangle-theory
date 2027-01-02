"""Finite tests of the cycle-space orbit argument (not its asymptotic bound).

Enumerate automorphisms, compare their two fixed-space dimensions, check
projection and conditional rank by contraction, and test the entropy step.
Run directly using Python 3.10+ and NetworkX. No other project files needed.
"""
from collections import Counter, defaultdict
from itertools import combinations
from math import comb, log2
from random import Random
import networkx as nx

if not __debug__:
    raise RuntimeError("Keep assertions enabled")
stats = Counter()
rng = Random(291104)


def edge(v, w):
    return min(v, w), max(v, w)


def bits(x):
    while x:
        q = x & -x
        yield q.bit_length()-1
        x ^= q


def rank(rows):
    pivots = {}
    for x in rows:
        while x:
            i = x.bit_length()-1
            if i not in pivots:
                pivots[i] = x
                break
            x ^= pivots[i]
    return len(pivots)


def basis(g, E):
    # Keep the chords as coordinates for the *dual* action.
    idx = {e: j for j, e in enumerate(E)}
    t = nx.minimum_spanning_tree(g)
    chords, rows = [], []
    for i, (v, w) in enumerate(E):
        if not t.has_edge(v, w):
            path = nx.shortest_path(t, v, w)
            rows.append((1 << i) + sum(1 << idx[edge(a, b)]
                                       for a, b in zip(path, path[1:])))
            chords.append(i)
    assert rank(rows) == len(E) + 1 - len(g)
    return chords, rows


def burnside(g, E, chords, rows):
    idx = {e: j for j, e in enumerate(E)}
    r = len(rows)
    aut = total = 0
    for perm in nx.isomorphism.GraphMatcher(g, g).isomorphisms_iter():
        move = [idx[edge(perm[v], perm[w])] for v, w in E]
        delta = [sum(1 << move[i] for i in bits(y)) ^ y for y in rows]
        z = r - rank(delta)
        # A changed chord acts on all fundamental cycles containing its image.
        dual = [sum(1 << j for j, y in enumerate(rows) if y >> move[i] & 1)
                ^ (1 << k) for k, i in enumerate(chords)]
        assert r - rank(dual) == z
        total += 1 << z
        aut += 1
    stats["automorphisms"] += aut
    assert total % aut == 0
    return total // aut


def contract(n, E, delete, keep):
    # Multigraph with a minimum-length cycle packing. Keep loops and pairs.
    parent = list(range(n))

    def root(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for j, (v, w) in enumerate(E):
        if not (delete | keep) >> j & 1:
            parent[root(v)] = root(w)
    vtx = {root(i) for i in range(n)}
    edges = {j: (root(E[j][0]), root(E[j][1])) for j in bits(keep)}
    for a, b in edges.values():
        parent[root(a)] = root(b)
    dim = len(edges) - len(vtx) + len({root(i) for i in vtx})
    return dim, edges


def pack(edges):
    # Enumerating all subsets here is confined to very small projections.
    counts = Counter()
    used = 0
    for k in range(1, len(edges)+1):
        for choice in combinations([i for i in edges if not used >> i & 1], k):
            F = sum(1 << i for i in choice)
            if used & F:
                continue
            parity = 0
            for i in choice:
                a, b = edges[i]
                parity ^= (1 << a) ^ (1 << b)
            if not parity:
                counts[F] += 1
                used |= F
    return tuple(counts)


def span(gens):
    values = [0]
    for y in gens:
        values.extend([x ^ y for x in values])
    return values


def entropy(c):
    n = sum(c.values())
    return sum((t/n) * log2(n/t) for t in c.values())


def conditional(values, U, B, cycles):
    if not cycles:
        return
    stats["conditional_samples"] += 1
    by_prefix = defaultdict(Counter)
    by_coset = defaultdict(Counter)
    t_by_coset = {}
    K = span(cycles)
    # Project away later coordinates before taking a coset. Every point
    # of this projection has the same number of extensions.
    samples = {x & (U | B) for x in values}
    for x in samples:
        w = (x & B).bit_count()
        t = sum(2*(x & F).bit_count() != F.bit_count() for F in cycles)
        coset = min(x ^ y for y in K)
        by_prefix[x & U][w] += 1
        by_coset[coset][w] += 1
        assert t_by_coset.setdefault(coset, t) == t
    for y, c in by_coset.items():
        t = t_by_coset[y]
        assert sum(c.values()) == len(K)
        assert max(c.values()) * (1 << t) <= comb(t, t // 2) * len(K)
        stats["checked_cosets"] += 1
    h1 = sum(sum(c.values()) * entropy(c) for c in by_prefix.values())
    h2 = sum(sum(c.values()) * entropy(c) for c in by_coset.values())
    assert h1 + 1e-7 >= h2
    # The non-cancellation bound must be unconditional, not per coset.
    for F in cycles:
        v = [F.bit_count()-2*(x & F).bit_count() for x in values]
        moment2, moment4 = sum(y*y for y in v), sum(y**4 for y in v)
        assert moment2 == len(values)*F.bit_count()
        assert moment4 <= 3/(1-(2/3)**0.5)**4 * len(values)*F.bit_count()**2
        assert sum(y != 0 for y in v)*moment4 >= moment2**2
        stats["moments"] += 1


def check_graph(g):
    E = sorted(edge(v, w) for v, w in g.edges)
    chords, rows = basis(g, E)
    count = burnside(g, E, chords, rows)
    r = len(rows)
    assert 2 <= count <= 2**r
    stats["graphs"] += 1
    stats["classes"] += count
    representatives = {}
    forms = [sum(1 << j for j, y in enumerate(rows) if y >> i & 1)
             for i in range(len(E))]
    for i, a in enumerate(forms):
        if a:
            representatives.setdefault(a, i)
    omega = list(representatives.values())
    N = len(omega)
    assert r <= N <= 3*r
    values = span(rows) if r <= 8 else None
    if N <= 8:
        masks = [sum(1 << omega[i] for i in bits(x)) for x in range(1 << N)]
    else:
        masks = [sum(1 << j for j in omega if rng.getrandbits(1)) for _ in range(22)]
    for A in masks:
        dim = rank(forms[i] for i in bits(A))
        assert A.bit_count() <= 3*dim
        assert contract(len(g), E, 0, A)[0] == dim
        stats["projections"] += 1
    for _ in range(7):
        rng.shuffle(omega)
        m = rng.randint(1, N)
        sizes = sorted(Counter(rng.randrange(m) for i in omega).values())
        U = good = top = 0
        for s in sizes:
            B = sum(1 << i for i in omega[top:top+s])
            top += s
            rho = rank(forms[i] for i in bits(U | B)) - rank(forms[i] for i in bits(U))
            inc, edges = contract(len(g), E, U, B)
            assert inc == rho
            if inc * 6 >= s:
                good += 1
                if values is not None and s <= 8:
                    cycles = pack(edges)
                    assert cycles
                    assert all(any(x & U == 0 and x & B == F for x in values)
                               for F in cycles)
                    conditional(values, U, B, cycles)
            U |= B
        assert 5*good >= len(sizes)
        stats["partitions"] += 1


def main():
    print("cycle-space orbit checks, NetworkX", nx.__version__)
    for g in nx.graph_atlas_g():
        if len(g) and nx.is_connected(g) and g.number_of_edges() >= len(g):
            check_graph(g)
    assert stats["graphs"] == 971  # connected graphs of orders 1..7 less trees
    for k in sorted(stats):
        print(k, stats[k])
    print("PASS")


if __name__ == "__main__":
    main()
