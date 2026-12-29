"""Finite checks for the affine Hamilton span. Python 3.10+, standard library.

None of the asymptotic results is inferred from this program. Run python -B affine.py.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb, factorial


def edge(i, j):
    assert i != j
    a, b = sorted((i, j))
    return 1 << (b * (b - 1) // 2 + a)


def complete(n):
    return (1 << comb(n, 2)) - 1


def members(x):
    while x:
        yield x & -x
        x &= x - 1


def tour(p):
    assert len(p) >= 3 and set(p) == set(range(len(p)))
    return sum(edge(i, j) for i, j in zip(p, p[1:] + p[:1]))


def all_tours(n):
    out = [tour((0,) + p) for p in permutations(range(1, n)) if p[0] < p[-1]]
    assert len(out) == len(set(out)) == factorial(n - 1) // 2
    return out


def rank(rows):
    base = {}
    for r in rows:
        while r:
            i = r.bit_length()
            if i not in base:
                base[i] = r
                break
            r ^= base[i]
    return len(base)


def star(n, i):
    return sum(edge(i, j) for j in range(n) if i != j)


def as_cycle(n, a):
    graph = [set() for _ in range(n)]
    for i, j in combinations(range(n), 2):
        if edge(i, j) & a:
            graph[i].add(j)
            graph[j].add(i)
    if any(len(v) != 2 for v in graph):
        return False
    reached, visit = set(), [0]
    while visit:
        x = visit.pop()
        if x not in reached:
            reached.add(x)
            visit.extend(graph[x] - reached)
    return len(reached) == n


def alternating(j):
    return tuple(sum(edge(i, (i+1) % j) for i in range(k, j, 2)) for k in (0, 1))


def matching_test():
    # Insert two terminals successively, cutting every possible third edge.
    j = 4
    m = edge(0, 2) | edge(1, 3)
    checks = 0
    while True:
        a, b = alternating(j)
        assert as_cycle(j, a | m) and as_cycle(j, b | m)
        # Subdivide common links by distinct vertices, including a longer last path.
        links = [(x, y) for x, y in combinations(range(j), 2) if edge(x, y) & m]
        p, u = 0, j
        for k, (x, y) in enumerate(links):
            chain = [x, u, y]
            u += 1
            if k == len(links) - 1:
                chain.insert(-1, u)
                u += 1
            p |= sum(edge(x0, y0) for x0, y0 in zip(chain, chain[1:]))
        assert as_cycle(u, a | p) and as_cycle(u, b | p)
        assert (a | p) ^ (b | p) == a | b
        if j == 40:
            break
        na, nb = alternating(j + 2)
        options = []
        for x, y in links:
            old = m ^ edge(x, y)
            fresh = [old | edge(i, j) | edge(z, j+1) for i, z in ((x, y), (y, x))]
            ok = [as_cycle(j+2, na | f) and as_cycle(j+2, nb | f) for f in fresh]
            assert sum(ok) == 1
            options.append(fresh[ok.index(True)])
            checks += 1
        m = options[(j // 2) % len(options)]
        j += 2
    print("Third matching: 4 through 40 terminals, edge splits checked", checks)


def block_tours(h, b):
    # Replace b disjoint edges of K_h by prescribed two-edge paths.
    # Every tour in any restoration of the old edges must use these blocks.
    blocks = [(2*i, h+i, 2*i+1) for i in range(b)] + [(x,) for x in range(2*b, h)]
    cycles = []
    for tail in permutations(range(1, len(blocks))):
        for rev in product((False, True), repeat=b):
            path = []
            for i in (0,) + tail:
                path.extend(blocks[i][::-1] if i < b and rev[i] else blocks[i])
            if path[1] > path[-1] and b == 0:
                continue
            if b and rev[0]:
                continue
            cycles.append(tour(path))
    assert len(cycles) == len(set(cycles)) == factorial(h-b-1)*(2**b)//2
    return cycles


def families():
    print("core b restored n m tours difference-rank linear-rank defect")
    for h in (6, 7, 8, 9):
        for b in range(1, min(h//2, 3)+1):
            n = h + b
            hosts = complete(h)
            short = []
            for i in range(b):
                e = edge(2*i, 2*i+1)
                short.append(e)
                hosts ^= e
                hosts |= edge(2*i, h+i) | edge(h+i, 2*i+1)
            cycles = block_tours(h, b)
            w = [c ^ cycles[0] for c in cycles]
            a, l = rank(w), rank(cycles)
            assert a == comb(h, 2) - h - b
            assert l == a+1
            for d in sorted({0, b}):
                g = hosts | sum(short[:d])
                assert all(c & g == c for c in cycles)
                if n <= 8:
                    assert set(cycles) == {c for c in all_tours(n) if c & g == c}
                defect = g.bit_count() - n - a
                assert defect == b+d
                print(h, b, d, n, g.bit_count(), len(cycles), a, l, defect)
    for n in range(4, 9):
        v = all_tours(n)
        a = rank(x ^ v[0] for x in v)
        assert a == comb(n, 2) - n and rank(v) == a + n % 2


def tiny(n):
    # Uniform hosts at p=1/2, conditioned on having at least one tour.
    # The mask of fair flips is either one star, two stars, or every edge.
    full = complete(n)
    stars = [star(n, i) for i in range(n)]
    masks = [stars[0], stars[0] | stars[1], full]
    tours = all_tours(n)
    total = 0
    hist = Counter()
    exact = [Q(0) for _ in masks]
    small = [Q(0) for _ in masks]
    for g in range(full+1):
        if g.bit_count() < n:
            continue
        v = [x for x in tours if x & g == x]
        if not v:
            continue
        total += 1
        w = [c ^ v[0] for c in v]
        a = rank(w)
        b = sum((g & s).bit_count() == 2 for s in stars)
        hist[g.bit_count() - n - a - b] += 1
        for i, f in enumerate(masks):
            pr = Q(1, 1 << rank(x & f for x in w))
            if n <= 5:
                # Directly multiply signs on whole tours, without using differences.
                relevant = g & f
                valid, subset = 0, relevant
                while True:
                    if len({(x & subset).bit_count() & 1 for x in v}) == 1:
                        valid += 1
                    if not subset:
                        break
                    subset = (subset-1) & relevant
                assert pr == Q(valid, 1 << relevant.bit_count())
            exact[i] += pr
            small[i] += Q(1, 1 << (g & f).bit_count())
    assert total == {4: 10, 5: 218, 6: 10078}[n]
    print("n", n, "hosts", total, "histogram of m-n-a-b", sorted(hist.items()))
    for i, f in enumerate(masks):
        # Ordinary no-flip term, largest one-star term at p=1/2.
        u = Q(3, 4)**f.bit_count()
        best = max(u * Q(1, 2)**(s & ~f).bit_count() for s in stars)
        assert exact[i] >= 2*small[i]  # one full star is in every mask
        print(" mask", i, "M", exact[i]/total, "conditional zero", small[i]/total,
              "ordinary U", u, "best star", best)


if __name__ == "__main__":
    matching_test()
    families()
    for n in (4, 5, 6):
        tiny(n)
    print("All finite comparisons passed.")
