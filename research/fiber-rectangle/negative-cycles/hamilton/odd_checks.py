"""Independent verification of minimum sign queries on odd Dirac graphs."""

from collections import Counter
from itertools import combinations
from pathlib import Path
from random import Random

from critical import tours
from dirac_basis import certificate
from verify_bases import rank

if not __debug__:
    raise RuntimeError("Run without -O")


def verify(n, edges, family=None):
    c = certificate(n, edges, exhaust=True)
    if family:
        assert c.family == family, (c.family, family)
    m = len(edges)
    a = m - n
    assert len(c.tests) == a + 1
    assert c.decision == (c.tests if a else ())
    assert set(c.edges) == set(edges)
    pos = {e: j for j, e in enumerate(c.edges)}
    tours_as_sets = []
    for t in c.tests:
        assert sorted(t) == list(range(n))
        r = {tuple(sorted((t[j - 1], t[j]))) for j in range(n)}
        assert len(r) == n and r <= pos.keys()
        tours_as_sets.append(r)
    assert rank(tours_as_sets) == a + 1
    rows = [sum(1 << pos[e] for e in r ^ tours_as_sets[0]) for r in tours_as_sets[1:]]
    dual = c.dual()
    assert len(dual) == a and tuple(rows) == c.differences
    for i, w in enumerate(dual):
        assert 0 < w < 1 << m
        assert all((w & row).bit_count() % 2 == (i == j) for j, row in enumerate(rows))
    assert c.witnesses([]) is None and c.witnesses(edges) is None
    if n <= 5:
        full = list(tours(n, c.edges))
        for f in range(1 << m):
            actual = {(f & r).bit_count() % 2 for r in full}
            minus = {e for e, i in pos.items() if f >> i & 1}
            got = c.witnesses(minus)
            assert (got is None) == (len(actual) == 1)
            if got is not None:
                signs = [len(minus & tours_as_sets[c.tests.index(t)]) % 2 for t in got]
                assert signs == [0, 1]
    return c.family


def small():
    counts = Counter()
    signs = 0
    for line in Path(__file__).with_name("flux_cases.txt").read_text("ascii").splitlines():
        n, code = map(int, line.split())
        if n % 2:
            edges = [
                (j, i)
                for i in range(n)
                for j in range(i)
                if not (code >> (i * (i - 1) // 2 + j) & 1)
            ]
            verify(n, edges, "odd-small")
            counts[n] += 1
            if n <= 5:
                signs += 1 << len(edges)
    assert counts == {3: 1, 5: 3, 7: 29, 9: 32, 11: 2516}
    print("all hosts through 7 and minimal hosts on 9,11", sorted(counts.items()), flush=True)
    print("all signings at 3 and 5 vertices", signs, flush=True)


def samples():
    counts = Counter()
    rng = Random(31127)

    def run(edges, family=None, permute=True):
        labels = list(range(n))
        if permute:
            rng.shuffle(labels)
        edges = [tuple(sorted((labels[i], labels[j]))) for i, j in edges]
        counts[verify(n, edges, family)] += 1

    def thin(edges, prob):
        deg = Counter(i for e in edges for i in e)
        result = []
        rng.shuffle(edges)
        for u, v in edges:
            if min(deg[u], deg[v]) > k + 1 and rng.random() < prob:
                deg[u] -= 1
                deg[v] -= 1
            else:
                result.append((u, v))
        return result

    for k in (6, 7, 8, 9):
        n = 2 * k + 1
        all_edges = list(combinations(range(n), 2))
        # A star, a clique or an edge-minimal internal graph in the larger part.
        blocks = [(i, j) for i, j in all_edges if j >= k]
        run([(i, j) for i, j in blocks if i <= k], "odd-blocks")
        run(blocks, "odd-blocks")
        for _ in range(3):
            run(thin(blocks, 1), "odd-blocks")
        for size in (3, 4):
            split = [(i, j) for i, j in all_edges if not size <= i <= k + 1 < j]
            run(split, "odd-cut" + str(size))
            for _ in range(5):
                run(thin(split, 1))
        # At v=0 the neighbourhood has two components. A path comparison
        # between components is needed even after internal labels vanish.
        disjoint = [
            (i, j)
            for i, j in all_edges
            if not (i == 0 and j > k + 1) and not (1 <= i <= 2 < j <= k + 1)
        ]
        run(disjoint, "odd-high", False)
        run(all_edges.copy(), "odd-high")
        for _ in range(8):
            run(thin(all_edges, 0.86))

    print("structural samples on 13,15,17,19", sum(counts.values()), sorted(counts.items()))
    n = 21
    run(list(combinations(range(n), 2)), "odd-high", False)
    print("K21 rank 189, witness and decision lists of 190 tours each")


if __name__ == "__main__":
    small()
    samples()
    print("all odd checks passed")
