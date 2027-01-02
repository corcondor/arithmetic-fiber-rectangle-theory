"""Verify the Fourier modes and the parity-preserving regular lift.

No assertion here uses an asymptotic theorem at a finite order. The
Hamilton decompositions at order 12 are checked explicitly. The other
tests stop at the regular multigraph, before the decomposition theorem.
"""

from collections import Counter
from itertools import combinations
from random import Random

from dirac_basis import certificate
from verify_bases import rank

if not __debug__:
    raise RuntimeError("Run without -O")


def edge(i, j):
    assert i != j
    return (i, j) if i < j else (j, i)


def cycle(vertices):
    return {edge(vertices[i - 1], v) for i, v in enumerate(vertices)}


def host(n, split):
    if split:
        # Complement of copies of K3,3
        return {
            (i, j) for i, j in combinations(range(n), 2) if i // 6 != j // 6 or i // 3 == j // 3
        }
    # Complement of copies of K4
    return {(i, j) for i, j in combinations(range(n), 2) if i // 4 != j // 4}


def degrees(graph):
    return Counter(v for e in graph for v in e)


def components(edges):
    adj = {}
    for x, y in edges:
        adj.setdefault(x, set()).add(y)
        adj.setdefault(y, set()).add(x)
    out = []
    left = set(adj)
    while left:
        s = min(left)
        order = [s]
        left.remove(s)
        for x in order:
            new = adj[x] & left
            order.extend(sorted(new))
            left -= new
        out.append(set(order))
    return out


def euler(edges, start):
    # Use indices so that two copies of the same edge remain distinguishable.
    adj = {}
    for i, (x, y) in enumerate(edges):
        adj.setdefault(x, []).append((i, y))
        adj.setdefault(y, []).append((i, x))
    stack, used, order = [start], set(), []
    while stack:
        x = stack[-1]
        if not adj[x]:
            order.append(stack.pop())
            continue
        i, y = adj[x].pop()
        if i not in used:
            stack.append(y)
            used.add(i)
    path = [edge(x, y) for x, y in zip(order, order[1:])]
    assert order[0] == order[-1] == start and Counter(path) == Counter(edges)
    return path


def squares(n, left, rng):
    chosen = []
    while True:
        for x, y in combinations(range(n), 2):
            common = [
                z for z in range(n) if z not in (x, y) and edge(x, z) in left and edge(y, z) in left
            ]
            if len(common) > 1:
                p, q = common[:2]
                left.difference_update(cycle([x, p, y, q]))
                if rng.randrange(2):
                    p, q = q, p
                chosen.extend((edge(x, p), edge(y, q)))
                break
        else:
            return chosen


def lift(n, graph, mode, bonus, rng):
    d = 2 * len(graph) // n
    assert degrees(graph) == Counter({i: d for i in range(n)})
    assert mode <= graph and all(h % 2 == 0 for h in degrees(mode).values())
    assert (len(mode) - (d + bonus) // 2 * n) % 2 == 0
    left = graph - mode
    chosen = squares(n, left, rng)
    packed = len(chosen) // 2
    residual = sorted(left)
    if bonus == 1:
        # Here these tests use only a complete host. Any pairing inside
        # the components followed by a cyclic linking matching works.
        assert len(graph) == n * (n - 1) // 2
        pairs = []
        for part in components(left):
            vertices = sorted(part)
            assert len(vertices) % 2 == 0
            pairs.extend(zip(vertices[::2], vertices[1::2]))
        assert len(pairs) == n // 2
        residual += [edge(pairs[i - 1][1], p[0]) for i, p in enumerate(pairs)]
    elif bonus == 2:
        # The two rows of triples of the K3,3 complements give a tour.
        h = sorted(range(n), key=lambda v: (v // 3 % 2, v))
        assert len(cycle(h)) == n and cycle(h) <= graph
        residual += sorted(cycle(h))
    assert len(residual) % 2 == 0
    assert all(h % 2 == 0 for h in degrees(residual).values())
    parts = components(residual)
    if bonus:
        assert len(parts) == 1
    odd = []
    for part in parts:
        edges = [e for e in residual if e[0] in part]
        if len(edges) % 2:
            odd.append((part, edges))
        else:
            chosen += euler(edges, min(part))[::2]
    assert len(odd) % 2 == 0
    for (a, ea), (b, eb) in zip(odd[::2], odd[1::2]):
        x, y = next((i, j) for i in sorted(a) for j in sorted(b) if edge(i, j) in graph)
        chosen += euler(ea, x)[1::2] + euler(eb, y)[1::2] + [edge(x, y)]
    result = Counter(mode) + Counter(chosen * 2)
    assert set(result) <= graph and max(result.values()) <= 4
    assert {e for e, w in result.items() if w % 2} == mode
    assert degrees(result.elements()) == Counter({i: d + bonus for i in range(n)})
    return packed, len(odd) // 2


def complete():
    rng = Random(3112)
    for n in range(4, 8):
        graph = set(combinations(range(n), 2))
        tree_free = sorted(e for e in graph if 0 not in e)
        t = n // 2
        checked = packings = joins = 0
        for index in range(1 << len(tree_free)):
            if (index.bit_count() - t * n) % 2:
                continue
            f = {e for j, e in enumerate(tree_free) if index >> j & 1}
            f |= {(0, v) for v, d in degrees(f).items() if d % 2}
            p, j = lift(n, graph, f, int(n % 2 == 0), rng)
            checked += 1
            packings += p
            joins += j
        assert checked == 1 << (n * (n - 3) // 2)
        print(
            "K", n, "lifts", checked, "squares", packings, "odd-component pairs", joins, flush=True
        )


def examples():
    rng = Random(613)
    tours = {
        "twoK33": [
            [0, 6, 1, 9, 2, 7, 8, 3, 4, 5, 10, 11],
            [0, 2, 1, 9, 10, 11, 3, 5, 4, 6, 7, 8],
            [0, 6, 2, 8, 1, 7, 5, 3, 9, 4, 11, 10],
            [0, 2, 1, 10, 3, 7, 4, 8, 6, 5, 11, 9],
            [0, 6, 3, 4, 10, 2, 11, 1, 9, 5, 8, 7],
        ],
        "threeK4": [
            [0, 5, 8, 1, 4, 9, 2, 6, 10, 3, 7, 11],
            [0, 5, 10, 1, 8, 7, 2, 4, 9, 3, 11, 6],
            [0, 5, 2, 10, 4, 11, 1, 8, 3, 6, 9, 7],
            [0, 9, 4, 3, 5, 11, 2, 8, 6, 1, 7, 10],
        ],
    }
    for split, key, triangles in [
        (False, "threeK4", [(0, 4, 8), (1, 5, 9)]),
        (True, "twoK33", [(0, 1, 2), (3, 4, 5)]),
    ]:
        graph = host(12, split)
        assert len(graph) == 48 and degrees(graph) == Counter({i: 8 for i in range(12)})
        selected = certificate(12, graph).tests
        listed = [cycle(t) for t in selected]
        assert all(len(t) == 12 and t <= graph for t in listed)
        assert rank([c ^ listed[0] for c in listed]) == 36
        a, b = triangles
        f = graph - cycle(a) - cycle(b)
        assert len(f) == 42 > 3 * 12
        # A four-tour realization must add a doubled perfect matching
        # on precisely the six triangle vertices. The split example has
        # no such matching, because no edge crosses between its triples.
        assert any(edge(x, y) in graph for x in a for y in b) == (not split)
        counts = Counter()
        for h in tours[key]:
            assert sorted(h) == list(range(12)) and cycle(h) <= graph
            counts.update(cycle(h))
        assert {e for e, w in counts.items() if w % 2} == f
        assert len(tours[key]) == 4 + split
        lift(12, graph, f, 2 * split, rng)
        print(key, "degree 8, rank 36, mode size 42, first power", len(tours[key]))
    for n in (12, 24, 36):
        for split in (False, True):
            graph = host(n, split)
            # Sample the full binary cycle space on a spanning tree, then
            # fix the size parity by toggling a specified triangle.
            tree = [(0, v) for v in range(1, n) if (0, v) in graph]
            for v in range(1, n):
                if (0, v) not in graph:
                    x = next(i for i in range(1, n) if (0, i) in graph and edge(i, v) in graph)
                    tree.append((x, v))
            free = sorted(graph - {edge(x, y) for x, y in tree})
            triangle = cycle((0, 1, 2) if split else (0, 4, 8))
            for _ in range(5):
                f = {e for e in free if rng.randrange(2)}
                parity = degrees(f)
                for x, y in reversed(tree):
                    if parity[y] % 2:
                        f.add(edge(x, y))
                        parity[x] += 1
                if len(f) % 2:
                    f ^= triangle
                lift(n, graph, f, 2 * split, rng)
    print("30 regular lifts on examples of orders 12, 24 and 36")
    print("all mode checks passed")


if __name__ == "__main__":
    complete()
    examples()
