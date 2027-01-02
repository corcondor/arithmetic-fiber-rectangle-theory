"""Verify the affine constructions with tours, ranks and integer amplitudes.

The checks recompute the edge sets from vertex orders and use the actual
phase on each tour. An amplitude N at a single setting and 0 elsewhere
means that the normalized Walsh readout is deterministic (N settings).
"""

from itertools import combinations
from random import Random

from tour_diameter import walsh
from tour_queries import complete_queries, endpoint_one

if not __debug__:
    raise RuntimeError("Run without -O")


def edge_mask(t, labels):
    assert sorted(t) == list(range(len(t)))
    return sum(labels[tuple(sorted((t[i - 1], v)))] for i, v in enumerate(t))


def add(table, x):
    while x:
        p = x.bit_length()
        if p not in table:
            table[p] = x
            return True
        x ^= table[p]
    return False


def validate(n, run_walsh):
    families = complete_queries(n)
    expected = {3: 0, 4: 2, 5: 4}.get(n, n - 1 - (n % 2))
    assert len(families) == expected
    keys = list(combinations(range(n), 2))
    labels = {e: 1 << j for j, e in enumerate(keys)}
    pivots = {}
    circuits = 0
    rng = Random(1832 + n)
    for family in families:
        base = edge_mask(family.tour(), labels)
        rows = [sum(labels[e] for e in r) for r in family.differences()]
        assert len(rows) == family.width
        assert set(family.tour()) == set(range(n))
        local = {}
        for j, row in enumerate(rows):
            assert row == base ^ edge_mask(family.tour(1 << j), labels)
            assert add(local, row)
            add(pivots, row)
        if not run_walsh:
            continue
        direct = []
        for u in range(1 << len(rows)):
            mask = edge_mask(family.tour(u), labels)
            control = base
            for i, r in enumerate(rows):
                if u >> i & 1:
                    control ^= r
            assert mask == control
            direct.append(mask)
        assert len(set(direct)) == len(direct)
        circuits += len(direct)
        if n <= 5:
            signs = range(1 << len(keys))
        else:
            signs = [0, (1 << len(keys)) - 1] + [rng.getrandbits(len(keys)) for _ in range(5)]
        for f in signs:
            spectrum = [(-1) ** ((h & f).bit_count() % 2) for h in direct]
            common_phase = spectrum[0]
            walsh(spectrum)
            target = family.readout(e for e, x in labels.items() if f & x)
            assert spectrum[target] == len(direct) * common_phase
            assert sum(v != 0 for v in spectrum) == 1
    expected_rank = n * (n - 3) // 2
    assert len(pivots) == expected_rank, (n, len(pivots), expected_rank)
    return len(families), expected_rank, circuits


def main():
    for size in range(4, 1100, 3):
        w = endpoint_one(size)
        assert sorted(w) == list(range(size)) and w[-1] % 3 == 1
        assert sorted(abs(x - y) for x, y in zip(w, w[1:])) == list(range(1, size))
    total = 0
    for n in range(3, 65):
        t, a, count = validate(n, n <= 21)
        if n <= 13 or n in (20, 21, 32, 63, 64):
            print("K", n, "queries", t, "rank", a, "settings enumerated", count, flush=True)
        total += count
    print("all ranks for n=3,...,64 and graceful endpoints through 1099")
    print("all", total, "tour settings for n=3,...,21")
    print("integer Walsh checks passed")


if __name__ == "__main__":
    main()
