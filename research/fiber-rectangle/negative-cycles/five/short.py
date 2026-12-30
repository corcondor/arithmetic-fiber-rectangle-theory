"""Minimum covers, decompositions and checkable lists for fifteen vertices."""

from itertools import combinations, permutations
import json
from pathlib import Path

from partitions import check, edges, negative, negative_partition, positive_partition, walecki

if not __debug__:
    raise RuntimeError("Run without -O")


def short_lists():
    p = (11, 4, 7, 3, 1, 12, 2, 8, 10, 0, 13, 9, 5, 14, 6)
    m = (7, 14, 2, 8, 4, 11, 0, 12, 13, 5, 10, 3, 1, 6, 9)

    def translate(order):
        return [[order[x] for x in walecki(15, j)] for j in range(7)]

    plus = translate(p)
    original = translate(m)
    change = [
        [0, 5, 12],
        [9, 7, 2, 1, 14, 6, 8, 3, 11, 5, 4, 10, 0, 13],
        [9, 12, 13, 11, 10, 8, 1, 4, 3, 2, 6, 7, 14],
    ]
    assert sorted(e for c in original[:2] for e in edges(c)) == sorted(
        e for c in change for e in edges(c)
    )
    minus = change + original[2:]
    return {
        "min_plus": plus,
        "min_minus": minus,
        "max_plus": positive_partition(3),
        "max_minus": negative_partition(1),
    }


def five_table():
    """All K5 signings modulo vertex switching and permutations."""
    labels = list(combinations(range(5), 2))
    index = {e: 1 << i for i, e in enumerate(labels)}

    def mask(t):
        return sum(index[e] for e in edges(t))

    circuits = sorted({mask(t) for k in range(3, 6) for t in permutations(range(5), k)})
    parts = [
        s
        for k in (2, 3)
        for s in combinations(circuits, k)
        if sum(x.bit_count() for x in s) == 10 and sum(s) == 1023
    ]
    assert len(parts) == 21
    cuts = [sum(b for (x, y), b in index.items() if ((a >> x) ^ (a >> y)) & 1) for a in range(16)]
    unseen = set(range(1024))
    print("K5 representative   orbit   frustration   negative parts   positive parts")
    while unseen:
        f = min(unseen)
        orbit = set()
        for p in permutations(range(5)):
            h = sum(index[tuple(sorted((p[x], p[y])))] for (x, y), b in index.items() if f & b)
            orbit.update(h ^ c for c in cuts)
        assert orbit <= unseen
        unseen.difference_update(orbit)
        lmin = min(x.bit_count() for x in orbit)
        sizes = [
            sorted({len(s) for s in parts if all((c & f).bit_count() % 2 == sign for c in s)})
            for sign in (1, 0)
        ]
        print(f, len(orbit), lmin, *sizes)


def main():
    five_table()
    data = short_lists()
    for key, rows in data.items():
        target = {"min_plus": 7, "min_minus": 8, "max_plus": 30, "max_minus": 30}[key]
        counts = check(3, rows, target, int("minus" in key))
        assert all(sum(negative(3, e) for e in edges(c)) % 2 == int("minus" in key) for c in rows)
        print("n 15", key, target, counts)
    cert = Path(__file__).with_name("fifteen.json")
    assert json.loads(cert.read_text(encoding="utf8")) == json.loads(json.dumps(data))
    print("all four certificates cover every edge exactly once")


if __name__ == "__main__":
    main()
