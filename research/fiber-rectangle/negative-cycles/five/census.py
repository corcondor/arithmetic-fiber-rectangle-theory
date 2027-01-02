"""Direct census for Zaslavsky's edge-disjoint negative circle question.

Every labelled simple support and every signing through five vertices.
The two maxima and the frustration index are computed independently.
"""

from functools import lru_cache
from itertools import combinations, permutations


def census(n):
    edges = list(combinations(range(n), 2))
    bit = {e: 1 << i for i, e in enumerate(edges)}
    masks = []
    for length in range(3, n + 1):
        for verts in permutations(range(n), length):
            if verts[0] == min(verts) and verts[1] < verts[-1]:
                path = zip(verts, verts[1:] + verts[:1])
                masks.append(sum(bit[tuple(sorted(e))] for e in path))
    assert len(set(masks)) == len(masks)
    cuts = [
        sum(b for (x, y), b in bit.items() if ((setmask >> x) ^ (setmask >> y)) & 1)
        for setmask in range(1 << (n - 1))
    ]

    @lru_cache(None)
    def unsigned(g):
        return max((1 + unsigned(g ^ c) for c in masks if g & c == c), default=0)

    @lru_cache(None)
    def negative(g, f):
        return max(
            (1 + negative(g ^ c, f & ~c) for c in masks if g & c == c and (f & c).bit_count() % 2),
            default=0,
        )

    full = (1 << len(edges)) - 1
    total = failed = complete = anti = nonanti = 0
    smallest = len(edges)
    for g in range(1 << len(edges)):
        p = unsigned(g)
        f = g
        while True:
            total += 1
            lmin = min(((f ^ cut) & g).bit_count() for cut in cuts)
            pm = negative(g, f)
            assert pm <= min(lmin, p)
            if pm != min(lmin, p):
                failed += 1
                complete += int(g == full)
                smallest = min(smallest, g.bit_count())
                if any(((f ^ cut) & g) == g for cut in cuts):
                    anti += 1
                else:
                    nonanti += 1
            if not f:
                break
            f = (f - 1) & g
    assert total == 3 ** len(edges)
    print(
        "n",
        n,
        "labelled",
        total,
        "failures",
        failed,
        "complete",
        complete,
        "antibalanced",
        anti,
        "other",
        nonanti,
        "min edges",
        smallest if failed else "-",
    )
    if n < 5:
        assert failed == 0
    if n == 5:
        assert failed == complete == anti == 16 and nonanti == 0 and smallest == 10
        assert unsigned(full) == 3 and negative(full, full) == 2
        assert min((full ^ c).bit_count() for c in cuts) == 4
        print("all-negative K5   packing 2   unsigned 3   frustration 4")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    for i in range(1, 6):
        census(i)
