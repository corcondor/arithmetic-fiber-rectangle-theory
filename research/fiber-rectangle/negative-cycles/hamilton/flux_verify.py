"""Independent verification of the finite part of the directed theorem.

Uses no compiler or graph library. Verify the supplied representatives by
a Burnside count plus nonisomorphism. Bound each index from above by the
gcd of explicit minors, using arbitrary-precision fraction-free elimination.
"""
from collections import Counter, defaultdict
from itertools import combinations
from math import gcd
from pathlib import Path
from random import Random

from burnside import count
from flux_hosts import minimal_hosts


def hosts():
    return [tuple(map(int, row.split())) for row in
            Path(__file__).with_name("flux_cases.txt").read_text(encoding="utf8").splitlines()]


def complement(n, code):
    assert 0 <= code < 1 << (n * (n - 1) // 2)
    f = [set() for _ in range(n)]
    for i in range(n):
        for j in range(i):
            if code >> (i * (i - 1) // 2 + j) & 1:
                f[i].add(j)
                f[j].add(i)
    d = n - 2 - n // 2
    assert max(map(len, f)) <= d
    if n >= 8:
        deficient = [i for i in range(n) if len(f[i]) < d]
        assert all(j in f[i] for i, j in combinations(deficient, 2))
    return f


def invariant(f):
    # The multisets of diagonal walk counts for each root are invariant.
    ans = []
    for v in range(len(f)):
        a = [int(x == v) for x in range(len(f))]
        profile = []
        for _ in range(len(f)):
            a = [sum(a[j] for j in row) for row in f]
            profile.append(a[v])
        ans.append(tuple(profile))
    return tuple(ans)


def isomorphic(f, fp, g, gp):
    n = len(f)
    possible = [[y for y in range(n) if gp[y] == x] for x in fp]
    order = sorted(range(n), key=lambda v: (len(possible[v]), -len(f[v])))
    seen = {}

    def visit(k):
        if k == n:
            return True
        i = order[k]
        for j in possible[i]:
            if j not in seen.values() and all((a in f[i]) == (b in g[j])
                                               for a, b in seen.items()):
                seen[i] = j
                if visit(k + 1):
                    return True
                del seen[i]
        return False

    return visit(0)


def chord_map(f):
    n = len(f)
    g = [sorted(set(range(n)) - {i} - row) for i, row in enumerate(f)]
    # Breadth-first tree rooted at the last vertex, independent of the
    # edge ordering used by the C++ program.
    order, tree = [n - 1], set()
    for u in order:
        for v in g[u]:
            if v not in order:
                order.append(v)
                tree.add(tuple(sorted((u, v))))
    assert len(order) == n
    chord = {(u, v): 0 for u in range(n) for v in g[u]
             if u < v and (u, v) not in tree}
    for j, e in enumerate(chord):
        chord[e] = j
    return g, chord


def tours(g, chord, rng):
    n = len(g)
    seen = set()
    # A deterministic candidate stream. All accepted paths are checked.
    for _ in range(8000):
        path, used = [0], {0}
        while len(path) < n:
            nxt = [v for v in g[path[-1]] if v not in used]
            if not nxt:
                break
            path.append(rng.choice(nxt))
            used.add(path[-1])
        if len(used) < n or 0 not in g[path[-1]] or tuple(path) in seen:
            continue
        seen.add(tuple(path))
        assert len(path) == n and set(path) == set(range(n))
        vec = [0] * len(chord)
        for u, v in zip(path, path[1:] + [0]):
            assert v in g[u]
            key = (min(u, v), max(u, v))
            if key in chord:
                vec[chord[key]] = 1 if u < v else -1
        yield vec


def determinant(a):
    # Bareiss' identity. Only the absolute value is needed.
    prev = 1
    n = len(a)
    for k in range(n - 1):
        p = next((i for i in range(k, n) if a[i][k]), None)
        if p is None:
            return 0
        a[k], a[p] = a[p], a[k]
        row = a[k]
        pivot = row[k]
        for i in range(k + 1, n):
            v = a[i]
            mult = v[k]
            for j in range(k + 1, n):
                x, rem = divmod(pivot * v[j] - mult * row[j], prev)
                assert rem == 0
                v[j] = x
        prev = pivot
    return abs(a[-1][-1])


def upper(f, code, expected):
    g, chord = chord_map(f)
    dim = len(chord)
    rng = Random(code + 101)
    stream = tours(g, chord, rng)
    pool, bound = [], 0
    for attempt in range(300):
        if len(pool) < 3 * dim + 10:
            for _ in range(dim + 9 if not pool else 4):
                p = next(stream, None)
                if p is None:
                    break
                pool.append(p)
        assert len(pool) > dim
        base, *rows = rng.sample(pool, dim + 1)
        det = determinant([[x - y for x, y in zip(a, base)] for a in rows])
        bound = gcd(bound, det)
        assert bound % expected == 0
        if bound == expected:
            return bound
    raise AssertionError(("inconclusive minor check", len(f), code, bound))


def parts(f):
    free = set(range(len(f)))
    components = []
    while free:
        order = [free.pop()]
        for i in order:
            for j in f[i] & free:
                order.append(j)
                free.remove(j)
        components.append(tuple(sorted(len(f[i]) for i in order)))
    return tuple(sorted(components))


def planar_order(f):
    # These five complements give the five plane graphs in the paper.
    # For each one the integral face labels give a lower bound 2(n-2).
    known = {
        ((0,),) * 4,                            # tetrahedron
        ((0,),) * 3 + ((1, 1),),               # triangular bipyramid
        ((0,),) + ((1, 1),) * 2,               # its subgraph
        ((1, 1),) * 3,                         # octahedron
        ((1, 1), (2, 2, 2, 2, 2)),             # pentagonal bipyramid
    }
    return 2 * (len(f) - 2) if parts(f) in known else 2


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    cases = hosts()
    assert cases == sorted(set(cases)) and {n for n, _ in cases} == set(range(3, 12))
    for n in range(3, 12):
        table = defaultdict(list)
        hist = Counter()
        for order, code in cases:
            if order != n:
                continue
            f = complement(n, code)
            roots = invariant(f)
            bucket = table[tuple(sorted(roots))]
            assert all(not isomorphic(f, roots, g, gp) for g, gp in bucket)
            bucket.append((f, roots))
            index = upper(f, code, planar_order(f))
            hist[index] += 1
        d = n - 2 - n // 2
        total = count(n, d) if n <= 7 else sum(minimal_hosts(n, d))
        assert sum(hist.values()) == total
        print("n", n, "distinct", total, "index bounds", *sorted(hist.items()), flush=True)
    print("PASS", len(cases), "hosts checked using big integers")


if __name__ == "__main__":
    main()
