"""Finite checks for the first failure of packing on a signed clique."""

from collections import Counter
from itertools import combinations, combinations_with_replacement, product, permutations
from math import comb

from reduce import Core, collapse, example, reduce_graph

if not __debug__:
    raise RuntimeError("Run without -O")


def clique(k, mask):
    s = [[0] * k for _ in range(k)]
    for p, (i, j) in enumerate(combinations(range(k), 2)):
        s[i][j] = s[j][i] = 1 - 2 * ((mask >> p) & 1)
    return tuple(map(tuple, s))


def orbit_masks(b):
    """Only permute equal spoke multiplicities, and flip vertices without spokes."""
    k = len(b)
    edge = list(combinations(range(k), 2))
    ind = {e: 1 << i for i, e in enumerate(edge)}
    maps = [
        [ind[tuple(sorted((p[i], p[j])))] for i, j in edge]
        for p in permutations(range(k))
        if tuple(b[i] for i in p) == b
    ]
    cuts = {
        sum(ind[i, j] for i, j in edge if v[i] != v[j])
        for v in product(*[(1,) if s else (-1, 1) for s in b])
    }
    seen = set()
    for mask in range(1 << len(edge)):
        if mask in seen:
            continue
        orbit = set()
        for m in maps:
            v = sum(x for i, x in enumerate(m) if mask >> i & 1)
            orbit.update(v ^ c for c in cuts)
        assert not orbit & seen
        seen.update(orbit)
        yield mask, len(orbit)
    assert len(seen) == 1 << len(edge)


def small_cores():
    # A switching at each explicit vertex can make all surviving spokes positive.
    for k in range(2, 6):
        for parity in (0, 1):
            profiles = Counter()
            total = 0
            for b in combinations_with_replacement(range((parity - k) % 2, k - 1, 2), k):
                for mask, count in orbit_masks(b):
                    x = Core(clique(k, mask), b)
                    assert x.absorb() == x
                    ell, p = x.values()
                    assert ell >= p
                    total += count
                    if ell > p:
                        profiles[ell - p] += count
                    if (parity == 0 and k <= 3) or (parity == 1 and k <= 4):
                        fail = (
                            (parity == 0 and k == 3) or (parity == 1 and k == 4)
                        ) and mask == 2 ** comb(k, 2) - 1
                        assert (ell > p) == fail
                        if fail:
                            assert b == (1,) * k and (ell, p) == ((2, 1) if k == 3 else (4, 2))
            if total:
                print(
                    "k",
                    k,
                    "n parity",
                    parity,
                    "normalized arrays",
                    total,
                    "deficits",
                    dict(sorted(profiles.items())),
                )


def cost(n, steps):
    return sum((n - i) // 6 - 1 - ((i + 1) // 2) for i in range(steps))


def threshold(n):
    return (2 * n - 6) if n % 2 else 3 * n // 2 - 4


def inequalities():
    for n in range(86, 3001):
        if n % 2 and n < 109:
            continue
        odd = n % 2
        h = 3 + odd
        steps = 25 if odd else 18
        spent = cost(n, steps)
        assert spent == (4 * n - 241 + n // 6 if odd else 3 * n - 132)
        assert spent > threshold(n)
        assert (comb(n, 2) - n * n // 4 + 2) // 3 >= threshold(n)
        for k in range(h + 1, steps):
            assert k * (n - 2 * k + 2) > 2 * threshold(n)
        if n in (86, 109):
            print("order", n, "deletion budget", spent, "first failure", threshold(n))


def witness(h, N, swap):
    s = example(h, N, swap)
    n = N + h
    assert h in (3, 4) and N >= 2 * h + 1
    cycles = []
    t = N // 2
    for i, j in product(range(h), range(t)):
        cycles.append((i, h + j, h + t + (i + j) % t))
    cycles.append((0, 1, 2))
    if h == 4:
        cycles.append((0, 3, n - 1))
    used = set()
    for a in cycles:
        for i, j in combinations(a, 2):
            e = tuple(sorted((i, j)))
            assert e not in used
            used.add(e)
        assert sum(s[i][j] < 0 for i, j in combinations(a, 2)) % 2
    assert len(used) == 3 * len(cycles)
    # The collapse gives an upper bound even before its sufficient lifting test.
    core = collapse(s, list(range(h)), routing=False)
    assert core.b == (-1,) * h
    assert core.offset == h * t
    ell, p = core.values()
    assert (ell, p) == (threshold(n), len(cycles))
    assert p == ell - (h - 2)
    if N >= 41:
        result = reduce_graph(s)
        assert result.values() == (ell, p)
        assert len(result.s) == h
    return ell, p


def main():
    small_cores()
    inequalities()
    for n in (10, 12, 13, 14, 15, 45, 46, 86, 109, 119, 120):
        h = 3 + n % 2
        pair = witness(h, n - h, False)
        assert witness(h, n - h, True) == pair
        print("order", n, "ell", pair[0], "packed", pair[1], "two assignments OK")
    print("all reduced tables, numerical inequalities and explicit packings verified")


if __name__ == "__main__":
    main()
