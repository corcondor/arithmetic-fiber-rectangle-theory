"""Exact single-root Fourier coefficients. Run with python -B phase_projection.py."""
from itertools import combinations, permutations
from math import cos, pi
from sys import argv

from bridge import fwht, series


def simple_cycles(n, edges):
    """Undirected simple cycles, one start and direction per edge mask."""
    lookup = {tuple(sorted(e)): 1 << i for i, e in enumerate(edges)}
    for j in range(3, n + 1):
        for seq in combinations(range(n), j):
            for tail in permutations(seq[1:]):
                if tail[0] > tail[-1]:
                    continue
                walk = (seq[0],) + tail + (seq[0],)
                bits = [lookup.get(tuple(sorted(e)), 0)
                        for e in zip(walk, walk[1:])]
                if all(bits):
                    yield set(seq), sum(bits)


def distances(n, edges, cycle):
    # Multi-source breadth-first search counts shortest paths to the cycle.
    d = [None] * n
    paths = [0] * n
    layer = list(cycle)
    for u in layer:
        d[u], paths[u] = 0, 1
    adj = [[] for _ in range(n)]
    for u, w in edges:
        adj[u].append(w)
        adj[w].append(u)
    for u in layer:
        for w in adj[u]:
            if d[w] is None:
                layer.append(w)
                d[w] = d[u] + 1
            if d[w] == d[u] + 1:
                paths[w] += paths[u]
    return d, paths


def project(n, edges, label):
    count = 1 << len(edges)
    tests = [(C, mask, *distances(n, edges, C))
             for C, mask in simple_cycles(n, edges)]
    on = off = absent = multi = 0
    for v in range(n):
        orders = [len(C) + 2 * ds[v] for C, _, ds, _ in tests if ds[v] is not None]
        limit = max([2 * n, *orders]) + 1
        coeff = []
        for x in range(count):
            mat = [[0] * n for _ in range(n)]
            for i, (a, b) in enumerate(edges):
                mat[a][b] = mat[b][a] = 1 - 2 * ((x >> i) & 1)
            coeff.append(series(mat, v, limit))
        f = [fwht(list(col)) for col in zip(*coeff)]
        for C, mask, ds, paths in tests:
            r = ds[v]
            if r is None:
                assert all(col[mask] == 0 for col in f)
                absent += 1
                continue
            k = len(C) + 2 * r
            assert all(col[mask] == 0 for col in f[:k])
            assert f[k][mask] == 2 * paths[v] * count
            assert all(col[mask] == 0 for col in f[k + 1::2])
            on += r == 0
            off += r > 0
            multi += paths[v] > 1
    print(label, "signings", count, "cycles", len(tests),
          "on/off/unreachable", on, off, absent, "multiple geodesics", multi)
    return on + off + absent


def energy(g, c):
    # Same bracket as the demonstrator, on 0 < g <= 1/4.
    lo, hi = 1., 1 + 2*g
    for _ in range(58):
        y = (lo + hi)/2
        if (y-1)*(y*y-g*g) - 2*g*g*(y+g*c) > 0:
            hi = y
        else:
            lo = y
    return (lo + hi)/2


def numerical():
    import numpy as np
    error = 0.
    for g in np.arange(1, 26)*.01:
        for a in range(361):
            z = np.exp(1j*pi*a/180)
            mat = [[1, g, g], [g, 0, g*z], [g, g*z.conjugate(), 0]]
            high = np.linalg.eigvalsh(mat)[-1]
            error = max(error, abs(energy(g, cos(pi*a/180))-high))
    print("NumPy eigvalsh, 9025 points, max error", float(error))
    assert error < 2e-14


def main():
    assert __debug__
    if argv[1:] == ["--numpy"]:
        numerical()
        return
    assert not argv[1:]
    pairs = sum(project(n, list(combinations(range(n), 2)), "K" + str(n))
                for n in (3, 4, 5))
    assert pairs == 216
    tri = [(0, 1), (1, 2), (2, 0)]
    project(7, tri + [(2, 3), (3, 4), (4, 5)], "tail + isolate")
    project(7, tri + [(0, 3), (1, 4), (3, 5), (4, 5), (5, 6)], "two routes")
    project(6, tri + [(a+3, b+3) for a, b in tri] +
            [(a, a+3) for a in range(3)], "prism")
    # A doubled nearest path reaches the triangle in order 3+2*3.
    # With two nearest paths at distance three its coefficient is four.
    print("First appearance and parity PASS")


if __name__ == "__main__":
    main()
