"""Direct, dependency-free checks of the examples and rank formula in Sections 8-9."""
from collections import Counter
from itertools import combinations, permutations


def edge(u, v):
    return tuple(sorted((u, v)))


def hamilton_masks(n, edges):
    bits = {e: 1 << i for i, e in enumerate(edges)}
    for p in permutations(range(1, n)):
        if p[0] > p[-1]:
            continue
        path = (0,) + p + (0,)
        cycle = [edge(u, v) for u, v in zip(path, path[1:])]
        if all(e in bits for e in cycle):
            yield sum(bits[e] for e in cycle)


def rank(rows):
    basis = {}
    for row in rows:
        while row:
            j = row.bit_length()
            if j not in basis:
                basis[j] = row
                break
            row ^= basis[j]
    return len(basis)


def check(name, n, edges, negative, expected, check_deletions):
    assert negative <= edges
    e = sorted(edges)
    h = list(hamilton_masks(n, e))
    assert h and len(h) == len(set(h))
    signs = sum(1 << i for i, pair in enumerate(e) if pair in negative)
    counts = Counter((signs & a).bit_count() % 2 for a in h)
    assert (counts[0], counts[1]) == expected
    if check_deletions:
        # A negative triangle or quadrangle survives deletion of each vertex.
        for v in range(n):
            def negative_cycle(seq):
                cyc = [edge(a, b) for a, b in zip(seq, seq[1:] + seq[:1])]
                return all(t in edges for t in cyc) and sum(t in negative for t in cyc) % 2
            assert any(negative_cycle(p) for size in (3, 4)
                       for p in permutations(set(range(n)) - {v}, size))
    d = rank(a ^ h[0] for a in h)
    # Compare against full enumeration, without quotienting by switching.
    mono = sum(len({(s & a).bit_count() % 2 for a in h}) == 1
               for s in range(1 << len(e)))
    assert mono == (1 << (len(e) - d))
    print(f"{name}: H+={counts[0]} H-={counts[1]} d={d} "
          f"monochromatic={mono}/{1 << len(e)}")


for r in (3, 4):
    first = set(combinations(range(r), 2))
    second = set(combinations(range(r, r+3), 2))
    matching = {(i, i+r) for i in range(3)}
    check(f"K{r}+K3, three joins", r+3, first | second | matching, first,
          (3, 0) if r == 3 else (0, 6), True)
check("K4, one negative edge", 4, set(combinations(range(4), 2)), {(0, 1)},
      (1, 2), False)

