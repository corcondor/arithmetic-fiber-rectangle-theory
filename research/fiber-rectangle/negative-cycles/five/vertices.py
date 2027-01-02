"""Vertex packings in signed cliques and the unequal-class construction."""

from functools import lru_cache
from itertools import combinations, permutations

if not __debug__:
    raise RuntimeError("Run without -O")


def partitions(n, cap):
    if n == 0:
        yield ()
    for j in range(min(n, cap), 0, -1):
        for rest in partitions(n - j, j):
            yield (j,) + rest


def take_three(sizes):
    """All class multisets of a triangle, up to equal class sizes."""
    for mult in ((3,), (2, 1), (1, 1, 1)):
        if len(sizes) < len(mult):
            continue
        seen = set()
        it = (
            permutations(range(len(sizes)), len(mult))
            if mult == (2, 1)
            else combinations(range(len(sizes)), len(mult))
        )
        for pos in it:
            key = tuple(sizes[i] for i in pos)
            if key in seen:
                continue
            seen.add(key)
            left = list(sizes)
            for i, c in zip(pos, mult):
                left[i] -= c
            if min(left) >= 0:
                yield len(mult) == 3, tuple(sorted((x for x in left if x), reverse=True))


@lru_cache(None)
def triples(sizes):
    ans = [0, 0]
    for neg, rest in take_three(sizes):
        ans[neg] = max(ans[neg], 1 + triples(rest)[neg])
    return tuple(ans)


def equalities(n):
    count = strict = 0
    for sizes in partitions(n, n):
        a, b = (sizes + (0, 0))[:2]
        t = min(n // 3, sum(s // 2 for s in sizes))
        pm = min(n // 3, (n - a) // 2, n - a - b)
        assert triples(sizes) == (t, pm)
        strict += pm < min(n // 3, n - a - b)
        count += 1
    return count, strict


def direct(n):
    """Enumerate every switching class using a positive star at zero."""
    bits = {pair: 1 << j for j, pair in enumerate(combinations(range(1, n), 2))}
    cycles = []
    for length in range(3, n + 1):
        for part in combinations(range(n), length):
            v = sum(1 << x for x in part)
            c = []
            for p in permutations(part[1:]):
                if p[0] >= p[-1]:
                    continue
                a = (part[0],) + p
                c.append(sum(bits.get(tuple(sorted((x, y))), 0) for x, y in zip(a, a[1:] + a[:1])))
            cycles.append((v, length, c))

    def pack(allowed):
        # At most two parts on <=7 vertices.
        if not allowed:
            return 0
        return 1 + any(x & y == 0 for x, y in combinations(allowed, 2))

    total = 1 << len(bits)
    for f in range(total):
        pos, neg, pt, nt = [], [], [], []
        for v, length, circuits in cycles:
            if n == 7 and length >= 5:
                # Both signs of interest already have a witness or are
                # fixed by the smaller lengths. At most 7 vertices.
                if pos and neg:
                    break
            mask = 0
            for circuit in circuits:
                mask |= 1 << ((f & circuit).bit_count() & 1)
                if mask == 3:
                    break
            if mask & 1:
                pos.append(v)
                if length == 3:
                    pt.append(v)
            if mask & 2:
                neg.append(v)
                if length == 3:
                    nt.append(v)
        assert pack(pos) == (n + pack(pt)) // 4
        assert pack(neg) == pack(nt)
    print("order", n, "switching classes", total, "general identities OK")


def main():
    for n in range(3, 8):
        direct(n)
    total = 0
    for n in range(1, 25):
        count, strict = equalities(n)
        total += count
        if n in (5, 6, 8, 12, 16, 20, 24):
            print("order", n, "partitions", count, "strict negative bounds", strict)
    print("class partitions checked", total)
    print("all vertex formulas verified")


if __name__ == "__main__":
    main()
