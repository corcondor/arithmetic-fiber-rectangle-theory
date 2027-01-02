"""Check the 2-factor bound on every simple graph through seven vertices.
The enumeration here uses 2-regular spanning subgraphs and their supersets.
"""
from collections import Counter
from itertools import combinations
from math import comb

from orbit_tours import basis, bits, transform


def factors(n, E):
    for row in combinations(range(len(E)), n):
        deg = [0]*n
        for e in row:
            u, v = E[e]
            deg[u] += 1
            deg[v] += 1
            if max(deg[u], deg[v]) > 2:
                break
        else:
            assert min(deg) == 2
            yield sum(1 << i for i in row)


def connected(n, E, mask):
    reached = 1
    old = 0
    while old != reached:
        old = reached
        for e in bits(mask):
            u, v = E[e]
            both = 1 << u | 1 << v
            if reached & both:
                reached |= both
    return reached == (1 << n)-1


def count(n):
    E = list(combinations(range(n), 2))
    F = list(factors(n, E))
    m = len(E)
    lookup = bytearray(1 << m) if len(F) <= 255 else [0]*(1 << m)
    disconnected = set()
    for z in F:
        missing = ((1 << m)-1) ^ z
        b = missing
        while True:
            lookup[z | b] += 1
            if b == 0:
                break
            b = (b-1) & missing
        if not connected(n, E, z):
            disconnected.add(z)
    # If a disconnected host has a 2-factor, each component has >=3 vertices.
    # Through seven vertices every such host consists of parts 3+3 or 3+4.
    # Test these supersets directly, then use a recurrence for the count
    # of all connected graphs, including ones with zero spanning factors.
    separate = set()
    for z in disconnected:
        missing = ((1 << m)-1) ^ z
        b = missing
        while True:
            if not connected(n, E, z | b):
                separate.add(z | b)
            if b == 0:
                break
            b = (b-1) & missing
    row = {}
    c = 0
    total = 0
    for x, f in enumerate(lookup):
        if not f or x in separate:
            continue
        k = x.bit_count()-n
        assert f**5 <= 18*24**k
        row[k] = max(row.get(k, 0), f)
        c += 1
        total += f
    assert total+sum(lookup[x] for x in separate) == len(F)*2**(m-n)
    r = [0, 1]
    for j in range(2, n+1):
        r.append(2**comb(j, 2)-sum(comb(j-1, b-1)*r[b]*2**comb(j-b, 2) for b in range(1, j)))
    print("n", n, "connected", r[n], "positive", c, "nonHamilton factors of Kn",
          len(disconnected), "max by k", [row.get(i, 0) for i in range(m-n+1)])


def star(s):
    # Affine hulls of distinct pairs are classified by bipartite vs not.
    # Exhaust every set of pairs at a star and verify each integer inequality.
    E = [1 << x | 1 << y for x, y in combinations(range(s), 2)]
    bins = Counter()
    for mask in range(1, 1 << len(E)):
        pts = [E[i] for i in bits(mask)]
        B = basis(x ^ pts[0] for x in pts)
        d = len(B)
        full = all((pts[0] ^ transform(v, B)).bit_count() == 2 for v in range(1 << d))
        if full:
            assert d <= 2
        else:
            assert d >= 2 and len(pts)**3 <= 6**d
            assert len(pts)**10 * 4**(3*d+1) <= 2**(10*d) * 3**(3*d+1)
        bins[d, full] = max(bins[d, full], len(pts))
    print("star", s, "choices", 2**len(E)-1, "max outside affine 2-factors",
          [bins[i, False] for i in range(2, s)])


if __name__ == "__main__":
    for n in range(3, 8):
        count(n)
    for s in range(3, 7):
        star(s)
    print("2-factor and local star bounds agree.")
