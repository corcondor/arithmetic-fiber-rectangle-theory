"""Checks for replacing vertices of a Hamiltonian graph by forced paths.
Standard Python 3.10+, with tour_groups.py. Run python -B path_lifts.py.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from tour_groups import adjacent, differences, family, pair, smith, three, tours


def rank(rows):
    basis = {}
    for v in rows:
        while v:
            i = v.bit_length()
            if i not in basis:
                basis[i] = v
                break
            v ^= basis[i]
    return len(basis)


def bvector(a):
    return sum((x & 1) << j for j, x in enumerate(a))


def affine(H):
    t = bvector(H[0])
    return rank(t ^ bvector(r) for r in H[1:])


def nonunit(d):
    return [x for x in d if x > 1]


def comp(g):
    rest = set(g)
    out = []
    while rest:
        start = min(rest)
        rest.remove(start)
        stack = [start]
        C = {start: 0}
        odd = False
        while stack:
            a = stack.pop()
            for x in g[a]:
                if x in rest:
                    C[x] = 1-C[a]
                    stack.append(x)
                    rest.remove(x)
                else:
                    odd |= C[x] == C[a]
        out.append((set(C), odd))
    return out


def turns(E, H, v):
    edges = []
    for t in H:
        a, b = sorted(u for u in adjacent(E)[v] if t[E.index(pair(u, v))])
        edges.append((a, b))
    g = {u: set() for f in edges for u in f}
    for a, b in edges:
        g[a].add(b)
        g[b].add(a)
    cm = comp(g)
    indicators = [tuple(int(a in C) for a, b in edges) for C, _ in cm]
    return edges, len(g)-len(cm), sum(odd for _, odd in cm), indicators


def graph(E, S):
    n = len(adjacent(E))
    ends = {i: (i, n+2*j+1) for j, i in enumerate(S)}
    paths = [pair(x, n+2*j) for j, i in enumerate(S) for x in ends[i]]
    E1 = ([pair(x, y) for a, b in E for x in ends.get(a, (a,))
           for y in ends.get(b, (b,))] + paths)
    return E1, ends, paths


def fibers(E, S, H):
    F1, ends, paths = graph(E, S)
    ids = {e: i for i, e in enumerate(F1)}
    L = []
    for t in H:
        inc = {v: [] for v in S}
        for (a, b), use in zip(E, t):
            if use:
                if a in inc:
                    inc[a].append(b)
                if b in inc:
                    inc[b].append(a)
        for bits in product((0, 1), repeat=len(S)):
            order = {v: sorted(inc[v], reverse=bool(x)) for v, x in zip(S, bits)}

            def end(a, b):
                return ends[a][order[a].index(b)] if a in ends else a

            row = [int(e in paths) for e in F1]
            for (a, b), use in zip(E, t):
                if use:
                    row[ids[pair(end(a, b), end(b, a))]] = 1
            L.append(tuple(row))
    return F1, sorted(L)


def inspect(E, H, S, direct, integral):
    F1, L = fibers(E, S, H)
    if direct:
        assert tours(F1) == L
    indicators = []
    extra = sum(a in S and b in S and any(t[i] for t in H)
                for i, (a, b) in enumerate(E))
    for v in S:
        _, add, odd, cc = turns(E, H, v)
        assert odd < 2 or len(adjacent(E)) >= 11
        indicators.extend(cc)
        extra += add
    aug = [row + tuple(h[i] for h in indicators) for i, row in enumerate(H)]
    assert affine(L) == affine(aug) + extra
    if integral:
        a = smith(differences(H))
        b = smith(differences(aug))
        c = smith(differences(L))
        assert len(b) == len(a) and len(c) == len(a) + extra
        assert nonunit(b) == nonunit(c)
        if not nonunit(a) or len(adjacent(E)) <= 10:
            assert nonunit(b) == nonunit(a)
        return len(L), len(c), affine(L), extra, nonunit(c)


def small():
    for n in range(3, 6):
        pool = list(combinations(range(n), 2))
        hosts = cases = direct = integ = 0
        for size in range(n, len(pool)+1):
            for e in combinations(pool, size):
                E = list(e)
                if max(max(u) for u in E) != n-1:
                    continue
                H = tours(E)
                if not H:
                    continue
                hosts += 1
                for k in range(n+1):
                    for S in combinations(range(n), k):
                        d = n <= 4 or k <= 1
                        z = n <= 4 or k == 1
                        inspect(E, H, S, d, z)
                        cases += 1
                        direct += d
                        integ += z
        assert hosts == {3: 1, 4: 10, 5: 218}[n]
        print("n", n, "hosts", hosts, "lifts", cases, "direct DFS", direct, "integer", integ)


def example(ident, mask):
    x = ident | (mask << 45)
    return [(a, b) for b in range(11) for a in range(b) if x >> (b*(b-1)//2+a) & 1]


def named():
    for i, m, expected in [(1341394673664, 111, 1), (906537549856, 1020, 0)]:
        E = example(i, m)
        H = tours(E)
        pairs, _, o, _ = turns(E, H, 10)
        a = smith(differences(H))
        h, u, b, gain, t = inspect(E, H, (10,), True, True)
        assert o == 2 and b-affine(H)-gain == expected
        print("host", i, "neighbors", m, "three-connected", three(E),
              "tours", len(H), "rank Q/F2", len(a), affine(H), "torsion", nonunit(a))
        print("pairs", sorted(Counter(pairs).items()))
        print("lift", h, "rank Q/F2", u, b, "torsion", t, "binary correction", expected)
        if expected:
            assert three(E) and len(E) == 19 and len(H) == 8
            assert all(0 < sum(x) < 8 for x in zip(*H))
            assert (h, u, b, gain, t) == (16, 11, 11, 4, [])
            assert a == [1]*6+[2]
    for q in range(2, 6):
        E = family(q)
        H = tours(E)
        S = (0, 1, q+1)
        out = inspect(E, H, S, False, True)
        assert out[-1] == [q]
        print("G", q, "three paths", out)

def submasks(m):
    t = m
    while True:
        yield t
        if not t:
            return
        t = (t-1) & m


def gram_purity(v, cut):
    # Rows on the smaller side, signed amplitudes without 1/sqrt(N).
    N = len(v)
    other = N-1-cut
    if other.bit_count() < cut.bit_count():
        cut, other = other, cut
    x, y = list(submasks(cut)), list(submasks(other))
    return F(sum(sum(v[a | t]*v[b | t] for t in y)**2 for a in x for b in x), N**2)


def transform(v):
    a, i = v[:], 1
    while i < len(a):
        for j in range(len(a)):
            if not (j & i):
                a[j], a[j+i] = a[j]+a[j+i], a[j]-a[j+i]
        i *= 2
    return a


def phase():
    for n in range(3, 9):
        N = 1 << n
        edges = [(i, (i+1) % n) for i in range(n)]
        best, sharp = F(1), F(1)
        samples = 0
        for chosen in range(1, N):
            A = [0]*n
            E = [e for j, e in enumerate(edges) if (chosen >> j) & 1]
            for a, b in E:
                A[a] |= 1 << b
                A[b] |= 1 << a
            v = [(-1)**sum((x >> a) & (x >> b) & 1 for a, b in E) for x in range(N)]
            t = transform(v)
            assert {u*u for u in t} <= {0, N*N >> rank(A)}
            # All linear terms via the full transform. Purity ignores them.
            minority = F(N-max(map(abs, t)), 2*N)
            assert minority >= F(1, 4)
            for cut in range(1, N//2):
                r = rank((row & cut) for j, row in enumerate(A) if not (cut >> j & 1))
                P = F(1, 1 << r)
                if n <= 6 or chosen == N-1:
                    assert gram_purity(v, cut) == P
                    samples += 1
                if not r:
                    continue
                ratio = minority / (1-P)
                best = min(best, ratio)
                if chosen < N-1:
                    sharp = min(sharp, ratio)
        want = F(1, 2) if n % 2 else F(2**(n//2-1)-1, 2**(n//2)-1)
        assert best == want and sharp == F(1, 2)
        print("cycle", n, "quadratic masks", N-1, "linear masks", N,
              "direct purity", samples, "best", best, "nonfull", sharp)


def separation():
    # Enumerate distinct sign responses modulo a constant in small examples.
    for E, S, expected in [(list(combinations(range(4), 2)), (0, 1), 2),
                            (list(combinations(range(5), 2)), (1,), 6),
                            (list(combinations(range(5), 2)), (0, 1), 6),
                            (family(2), (0, 1), 2), (family(3), (0, 1), 2)]:
        E1, HH = fibers(E, S, tours(E))
        cols = [bvector(col) for col in zip(*HH)]
        words = {0}
        for v in cols:
            words |= {v ^ w for w in words}
        n = len(HH)
        weights = [min(v.bit_count(), n-v.bit_count()) for v in words]
        d = min(x for x in weights if x)
        assert d == expected
        print("n", len(adjacent(E)), "m", len(E), "paths", len(S),
              "responses", len(words), "tours", n, "minimum minority", d)


if __name__ == "__main__":
    small()
    named()
    phase()
    separation()
