"""Signed complete graph with five groups of r vertices.

Construct optimal negative and positive edge packings that partition every
edge, together with vertex packings and two Hamilton tours. Computations
use ordinary integer labels. No numerical optimization is involved.
"""

from collections import Counter
from itertools import combinations, product
from math import comb

if not __debug__:
    raise RuntimeError("Run without -O")


def edges(tour):
    return [tuple(sorted(e)) for e in zip(tour, tour[1:] + tour[:1])]


def negative(r, e):
    return e[0] // r != e[1] // r


def check(r, cycles, size, parity=None):
    used = Counter()
    assert len(cycles) == size
    for tour in cycles:
        assert len(tour) >= 3 and len(set(tour)) == len(tour)
        row = edges(tour)
        if parity is not None:
            assert sum(negative(r, e) for e in row) % 2 == parity
        used.update(row)
    assert used == Counter(combinations(range(5 * r), 2))
    return dict(sorted(Counter(map(len, cycles)).items()))


def vertex_packing(r, neg):
    assert r % 3 == 0
    if neg:
        return [
            [(i + j) % 5 * r + 3 * t + j for j in range(3)]
            for i, t in product(range(5), range(r // 3))
        ]
    return [list(range(x, x + 3)) for x in range(0, 5 * r, 3)]


def hamilton(r, neg):
    assert r >= 2
    path = list(range(5 * r))
    if not neg:
        path.insert(2 * r - 1, path.pop(r - 1))
    return path


# Nonzero points of F_2^4. Each of the five triples is a line.
LINES = [(1, 2, 3), (4, 8, 12), (5, 10, 15), (6, 11, 13), (7, 9, 14)]
PORTS = [(4, 10), (13, 14), (7, 12), (3, 15), (1, 11)]


def point(p, s, t):
    for j, line in enumerate(LINES):
        if p in line:
            return (3 * j + line.index(p)) * s + t
    raise ValueError(p)


def cross(s):
    """Remove the five lines, then replace each triangle by s**2 triangles."""
    for x, y in combinations(range(1, 16), 2):
        z = x ^ y
        if z <= y or any(x in line and y in line for line in LINES):
            continue
        for i, j in product(range(s), repeat=2):
            yield point(x, s, i), point(y, s, j), point(z, s, (i + j) % s)


def all_triangles(s):
    """Use the cross triangles outside, and a Bose system inside each group."""
    assert s % 2 == 1
    out = list(cross(s))
    for group in range(5):
        offset = 3 * s * group
        out += [tuple(offset + j * s + i for j in range(3)) for i in range(s)]
        for i, j in combinations(range(s), 2):
            mid = ((i + j) * ((s + 1) // 2)) % s
            for a in range(3):
                start = offset + a * s
                out.append((start + i, start + j, offset + (a + 1) % 3 * s + mid))
    return out


def walecki(r, j):
    assert r % 2 and 0 <= j < r // 2
    h = (r - 1) // 2
    return [r - 1, j] + [(j + (-1) ** t * ((t + 1) // 2)) % (2 * h) for t in range(1, 2 * h)]


def negative_partition(s):
    """Rotate edges at a port through an internal Hamilton cycle."""
    assert s % 2 == 1
    r = 3 * s
    triples = list(cross(s))
    third = {}
    for i, tri in enumerate(triples):
        for a, b in combinations(tri, 2):
            c = next(z for z in tri if z not in (a, b))
            third[a, b] = third[b, a] = (i, c)
    spent, cycles = set(), []
    for group, pair in enumerate(PORTS):
        ports = [point(p, s, t) for p in pair for t in range(s)]
        for j in range(r // 2):
            w = ports[j]
            t = [group * r + x for x in walecki(r, j)]
            for a, b in zip(t, t[1:] + t[:1]):
                index, z = third[a, w]
                assert index not in spent
                spent.add(index)
                cycles.append((a, z, w, b))
    return cycles + [t for i, t in enumerate(triples) if i not in spent]


def split_matchings(r, allowed):
    """Peel a 1-factor at a time from a regular bipartite graph."""
    result = []
    adj = [{y for x, y in allowed if x == i} for i in range(r)]
    while adj[0]:
        match = {}

        def extend(x, seen):
            for y in sorted(adj[x]):
                if y not in seen:
                    seen.add(y)
                    if y not in match or extend(match[y], seen):
                        match[y] = x
                        return True
            return False

        for i in range(r):
            assert extend(i, set())
        perm = [0] * r
        for y, x in match.items():
            adj[x].remove(y)
            perm[x] = y
        result.append(perm)
    assert not any(adj)
    return result


def positive_partition(r):
    """Each class pair at distance 1 supplies three matchings for paths.

    The pairs at distance 2 hold positive triangles and one matching per
    pair. Each edge of such a matching closes one path of length three.
    """
    assert r >= 3 and r % 2 == 1

    def v(i, a):
        return (i % 5) * r + a % r

    cycles, maps = [], []
    for i in range(5):
        special = r % 4 == 1 and i == 4
        if special:
            # Within offsets -2 through 2, reserve a 2-factor of
            # disjoint squares and one hexagon. Split its complement.
            keep = {(a, (a + d) % r) for a in range(r) for d in range(-2, 3)}
            for a in range(0, r - 3, 2):
                cycles.append((v(i, a), v(i + 1, a), v(i, a + 1), v(i + 1, a + 1)))
                keep.difference_update(product((a, a + 1), repeat=2))
            base = r - 3
            block = []
            for j in range(3):
                x, y = base + j, base + (j + 1) % 3
                keep.remove((x, x))
                keep.remove((y, x))
                block += [v(i, x), v(i + 1, x)]
            cycles.append(tuple(block))
            maps.append(split_matchings(r, keep))
            start, stop = 3, r - 2
        else:
            offsets = (-1, 0, 1) if r % 4 == 3 else (-2, -1, 2)
            maps.append([[(a + d) % r for a in range(r)] for d in offsets])
            start, stop = (2, r - 1) if r % 4 == 3 else (3, r - 2)

        assert (stop - start) % 4 == 0 and len(maps[i]) == 3
        for d in range(start, stop, 4):
            for a in range(r):
                # The four offsets are d, d+1, d+2, d+3.
                cycles.append((v(i, a), v(i + 1, a + d), v(i, a - 1), v(i + 1, a + d + 2)))

    if r % 4 == 1:
        # Pair the remaining offsets 0,1 on layers (0,1) and (2,3).
        for i in (0, 2):
            for a in range(r):
                cycles.append((v(i, a), v(i + 1, a), v(i + 2, a + 1), v(i + 1, a + 1)))

    for i in range(5):
        for a in range(r):
            path, z = [v(i, a)], a
            for j in range(3):
                z = maps[(i + j) % 5][j][z]
                path.append(v(i + j + 1, z))
            cycles.append(tuple(path))
            port = v(i + 3, z)
            # The matching with midpoint a uses every local vertex except a.
            for j in range(1, r // 2 + 1):
                cycles.append((port, v(i, a - j), v(i, a + j)))
    return cycles


def main():
    port_triples = {
        tuple(sorted((x, w, x ^ w)))
        for line, pair in zip(LINES, PORTS)
        for x, w in product(line, pair)
    }
    assert len(port_triples) == 30
    assert all(sum(x in group for x in tri) <= 1 for group in LINES for tri in port_triples)
    for r in range(3, 32, 2):
        m = comb(5 * r, 2)
        inside = 5 * comb(r, 2)
        plus = check(r, positive_partition(r), (m + inside) // 4, 0)
        if r % 3:
            continue
        s = r // 3
        minus = check(r, negative_partition(s), 10 * r**2 // 3, 1)
        check(r, all_triangles(s), m // 3)
        for sign in (0, 1):
            vertices = vertex_packing(r, sign)
            assert sorted(x for c in vertices for x in c) == list(range(5 * r))
            for c in vertices + [hamilton(r, sign)]:
                assert sum(negative(r, e) for e in edges(c)) % 2 == sign
        print("n", 5 * r, "negative", minus, "positive", plus)
        print(
            "unrestricted",
            m // 3,
            "frustration",
            4 * r**2,
            "gap",
            min(m // 3, 4 * r**2) - sum(minus.values()),
        )
    print("positive partitions checked for every odd r from 3 to 31")
    print("all partitions, packings and tour signs verified")


if __name__ == "__main__":
    main()
