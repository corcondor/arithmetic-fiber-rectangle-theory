"""Check face flux, Hamilton saturation and the gap on glued cubes.

Python 3.10+, standard library, assertions on.  No graph library and no list
of tours obtained from the octahedron recursion.  DFS is on the primal graph.
"""
from collections import Counter, defaultdict
from itertools import combinations, permutations, product
from math import comb, gcd, prod


def bits(mask):
    while mask:
        low = mask & -mask
        yield low.bit_length() - 1
        mask ^= low


def octahedra(choices):
    # Glue a fresh octahedron to a triangular face in the spherical dual.
    triangles, blocks = [(0, 1, 2)], []
    for i, choice in enumerate([0] + choices):
        outer = triangles.pop(choice)
        inner = tuple(range(3 * i + 3, 3 * i + 6))
        blocks.append(outer + inner)
        if not i:
            triangles.append(outer)
        triangles.extend(tuple(sorted(t)) for t in product(*zip(outer, inner)) if t != outer)
    return sorted(triangles), blocks


def primal(facets):
    incident = defaultdict(list)
    for i, tri in enumerate(facets):
        for pair in combinations(tri, 2):
            incident[pair].append(i)
    nbr, dual = [0] * len(facets), {}
    for (x, y), (i, j) in sorted(incident.items()):
        nbr[i] |= 1 << j
        nbr[j] |= 1 << i
        dual[i, j] = dual[j, i] = (x, y)
    assert all(a.bit_count() == 3 for a in nbr)
    return nbr, dual


def cycles(nbr, spanning=True):
    n = len(nbr)
    path = []

    def visit(x, free):
        path.append(x)
        if (not spanning or not free) and len(path) >= 3:
            if nbr[x] >> path[0] & 1 and path[1] < x:
                yield tuple(path)
        for y in bits(free & nbr[x]):
            yield from visit(y, free ^ (1 << y))
        path.pop()

    for start in range(1 if spanning else n):
        yield from visit(start, (1 << n) - (2 << start))


def sides(c, dual, f):
    # Delete the crossed dual edges. The component of face zero is one side.
    cut = {dual[u, v] for u, v in zip(c, c[1:] + c[:1])}
    masks = [0] * f
    for x, y in set(dual.values()) - cut:
        masks[x] |= 1 << y
        masks[y] |= 1 << x
    seen = todo = 1
    while todo:
        a = todo & -todo
        todo ^= a
        nxt = masks[a.bit_length() - 1] & ~seen
        seen |= nxt
        todo |= nxt
    assert all(((seen >> x) ^ (seen >> y)) & 1 for x, y in cut)
    return seen, ((1 << f) - 1) ^ seen


def turning_table(facets, nbr, dual):
    # Orient every triangle coherently. The ends of a directed dual side
    # determine the signs of the two face contributions on the primal edge.
    oriented = {}
    pending = [(0, facets[0])]
    while pending:
        i, tri = pending.pop()
        if i in oriented:
            continue
        oriented[i] = tri
        for x, y in zip(tri, tri[1:] + tri[:1]):
            j, = (k for k in bits(nbr[i]) if set(dual[i, k]) == {x, y})
            z, = set(facets[j]) - {x, y}
            pending.append((j, (y, x, z)))
    pos = {}
    for (i, j), (x, y) in dual.items():
        tri = oriented[i]
        pos[i, j] = (x, y) if tri[(tri.index(x) + 1) % 3] == y else (y, x)
    assert all(pos[j, i] == (b, a) for (i, j), (a, b) in pos.items())
    return pos


def potential(angles, pos, q):
    # Route prescribed face sums to a root in the dual by a tree.
    parent = {0: -1}
    order = [0]
    for x in order:
        for a, y in pos.values():
            if a == x and y not in parent:
                parent[y] = x
                order.append(y)
    assert len(order) == len(angles)
    rem = list(angles)
    flow = Counter()
    for x in order[:0:-1]:
        y = parent[x]
        flow[x, y] = rem[x] % q
        flow[y, x] = -rem[x] % q
        rem[y] += rem[x]
    assert rem[0] % q == 0
    assert all(sum(flow[a, b] for a, b in pos.values() if a == x) % q == z % q
               for x, z in enumerate(angles))
    return {e: flow[pair] for e, pair in pos.items()}


def projected(nbr, gain, q):
    # Independent eigenvector recursion in Z[z]/(z^q-1). For vertex set U
    # take min(U) as the root. Inclusion-exclusion removes all missing sites.
    n = len(nbr)
    out = [[0] * q for _ in range(n + 1)]
    for mask in range(1, 1 << n):
        vs = list(bits(mask))
        r, m = vs[0], len(vs)
        psi = [{x: [int(x == r)] + [0] * (q - 1) for x in vs}]
        energy = [None]
        for j in range(1, n - r + 1):
            rhs = {x: [0] * q for x in vs}
            for x in vs:
                for y in bits(nbr[x] & mask):
                    for a, p in enumerate(psi[-1][y]):
                        rhs[x][(a + gain[x, y]) % q] += p
            energy.append(rhs[r])
            rhs[r] = [0] * q
            if j >= max(m, 3):
                weight = (-1) ** (j - m) * comb(n - r - m, j - m)
                for a, p in enumerate(energy[j]):
                    out[j][a] += weight * p
            for x in vs[1:]:
                for k in range(1, j):
                    for a, u in enumerate(energy[k]):
                        if u:
                            for b, v in enumerate(psi[j-k][x]):
                                rhs[x][(a+b) % q] -= u * v
            psi.append(rhs)
    return out


def check_geometry(facets, nbr, dual, use_energy):
    f = max(max(t) for t in facets) + 1
    n = len(nbr)
    w = [sum(x in tri for tri in facets) - 2 for x in range(f)]
    d = gcd(*w)
    q = 2 * (n - 2) // d
    assert sum(w) == d * q
    pos = turning_table(facets, nbr, dual)
    gain = potential([a // d for a in w], pos, q)
    table = [[0] * q for _ in range(n + 1)]
    masks = [sum(1 << x for x in tri) for tri in facets]
    for c in cycles(nbr, False):
        j = len(c)
        a = sum(gain[x, y] for x, y in zip(c, c[1:] + c[:1])) % q
        weights = []
        for s in sides(c, dual, f):
            interior = sum(b & s == b for b in masks)
            total = sum(w[x] for x in bits(s))
            assert total == j - 2 + 2 * interior
            weights.append(total // d)
            table[j][total // d] += 1
        assert sorted(weights) == sorted((a, (-a) % q))
    if use_energy:
        assert projected(nbr, gain, q) == table
    print("faces", f, "n", n, "modulus", q, "oriented cycle counts",
          [(j, sum(row)) for j, row in enumerate(table) if any(row)])
    if use_energy:
        for j, row in enumerate(table):
            if any(row):
                print("  energy", j, row)


def walsh(side, f):
    # Set the last face sign from the parity constraint, then transform.
    a = [0] * (1 << (f - 1))
    for s in side:
        if s >> (f - 1):
            s ^= (1 << f) - 1
        a[s] += 1
    m = 1
    while m < len(a):
        for j in range(0, len(a), 2 * m):
            for k in range(j, j + m):
                a[k], a[k + m] = a[k] + a[k + m], a[k] - a[k + m]
        m *= 2
    return a


def exact_lattice(rows, rank, index):
    # Euclidean row reduction. A unit maximal minor after dropping the
    # dependent directions is not assumed. Compute the determinantal divisor
    # using a second reduction on the transpose.
    def basis(data):
        b = {}
        for z in data:
            z = tuple(z)
            while any(z):
                i = next(i for i, a in enumerate(z) if a)
                if z[i] < 0:
                    z = tuple(-x for x in z)
                if i not in b:
                    b[i] = z
                    break
                if z[i] < b[i][i]:
                    b[i], z = z, b[i]
                m = z[i] // b[i][i]
                z = tuple(x - m * y for x, y in zip(z, b[i]))
        return b
    b = basis(rows)
    assert len(b) == rank
    # Reduce the columns as generators of a full-rank lattice with rank
    # rows. The product is the gcd of all maximal minors.
    c = basis(zip(*b.values()))
    assert len(c) == rank and prod(c[i][i] for i in c) == index


def check_binary(choices, label):
    tris, blocks = octahedra(choices)
    nbr, dual = primal(tris)
    t, f = len(blocks), 3 * len(blocks) + 3
    h = 3 * 2 ** t
    tours = list(cycles(nbr))
    assert len(nbr) == 6 * t + 2 and len(tours) == h
    usage = Counter(tuple(sorted((x, y))) for c in tours for x, y in zip(c, c[1:] + c[:1]))
    assert len(usage) == 9 * t + 3 and set(usage.values()) == {2 * h // 3}
    side = [sides(c, dual, f)[0] for c in tours]
    rows = [[1] * f]
    for s in side:
        for u in (s, ((1 << f) - 1) ^ s):
            rows.append([((u >> j) & 1) - ((side[0] >> j) & 1) for j in range(f)])
        assert all(sum((s >> j) & 1 for j in block) == 3 for block in blocks)
    exact_lattice(rows, f - t + 1, 6)
    spectrum = walsh(side, f)
    predicted = {}
    for mask in range(1 << t):
        r = 0
        for i in bits(mask):
            r ^= sum(1 << x for x in blocks[i])
        assert not mask or r.bit_count() >= 6
        predicted[r & ((1 << (f - 1)) - 1)] = h * (-1) ** mask.bit_count()
    assert len(predicted) == 2 ** t
    assert {j: a for j, a in enumerate(spectrum) if abs(a) == h} == predicted
    assert max(x for x in spectrum if abs(x) < h) == h // 3
    assert min(x for x in spectrum if abs(x) < h) == -h // 3
    print(label, "t", t, "tours", h, "classes", len(spectrum),
          "one sign", len(predicted), "min minority", h // 3,
          "free rank", t - 1, "torsion order 6")
    return tris, blocks, nbr, dual, side


def check_roots(blocks, side, q):
    # For q=2,3,4,6 twice the cosine is integral. Enumerate the entire
    # face group without using any analytic test for equality.
    cosine = {2: (2, -2), 3: (2, -1, -1), 4: (2, 0, -2, 0),
              6: (2, 1, -1, -2, -1, 1)}[q]
    t, h = len(blocks), len(side)
    f = 3 * t + 3
    supports = [list(bits(s)) for s in side]
    predicted = set()
    for x in product(range(q), repeat=t):
        if 6 * sum(x) % q == 0:
            values = [0] * f
            for a, b in zip(x, blocks):
                for i in b:
                    values[i] = (values[i] + a) % q
            predicted.add(tuple(values))
    assert len(predicted) == gcd(6, q) * q ** (t - 1)
    peaks, low, high = set(), 2 * h, -2 * h
    for v in product(range(q), repeat=f - 1):
        a = v + (-sum(v) % q,)
        s = sum(cosine[sum(a[j] for j in support) % q] for support in supports)
        if abs(s) == 2 * h:
            peaks.add(a)
        else:
            low, high = min(low, s), max(high, s)
    assert peaks == predicted
    assert high == (4 + cosine[1]) * h // 3
    assert low == (-high if q % 2 == 0 else -h)
    print("roots", q, "t", t, "classes", q ** (f-1), "peaks", len(peaks),
          "mixed twice-sum", low, high)


def orbit_test(t, direct):
    # Burnside on even subsets of the 3(t+1) faces.
    f, r = 3 * (t + 1), 0
    maps = []
    for p in permutations(range(3)):
        for flip in (False, True):
            perm = [3 * (t - i if flip else i) + p[a] for i in range(t+1) for a in range(3)]
            maps.append(perm)
            vis, lengths = set(), []
            for i in range(f):
                if i in vis:
                    continue
                start = len(vis)
                while i not in vis:
                    vis.add(i)
                    i = perm[i]
                lengths.append(len(vis) - start)
            r += 1 << (len(lengths) - int(any(x % 2 for x in lengths)))
    u, v = divmod(r, 12)
    assert not v
    ex = (2 ** t + 2 ** ((t + 1) // 2)) // 2
    if direct:
        classes, unique = set(), set()
        layer = [63 << (3 * i) for i in range(t)]
        special = {0}
        for x in layer:
            special |= {m ^ x for m in special}
        for mask in range(1 << f):
            if mask.bit_count() % 2 or mask in classes:
                continue
            canon = min(sum(1 << p[j] for j in bits(mask)) for p in maps)
            classes.add(canon)
            if mask in special:
                unique.add(canon)
        assert len(classes) == u and len(unique) == ex
    print("chain", t, "orbits", u, "exceptional orbits", ex)


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    for t in range(1, 6):
        tris, blocks, nbr, dual, side = check_binary([-1] * (t - 1), "chain")
        if t <= 2:
            check_geometry(tris, nbr, dual, t == 1)
        for q in ({1: (2, 3, 4, 6), 2: (3, 4)}.get(t, ())):
            check_roots(blocks, side, q)
    # The second attachment uses a non-opposite port. The next two
    # cases attach three and four fresh cubes to the initial one.
    for choices in ([-1, 1], [1, 1, 1], [1, 1, 1, 1]):
        check_binary(choices, "other")
    for t in (2, 3, 4, 5, 10, 20):
        orbit_test(t, t <= 4)
    print("PASS")


if __name__ == "__main__":
    main()
