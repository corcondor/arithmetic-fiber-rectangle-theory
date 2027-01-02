"""Independent word sums on the two parity tables with one extra column.

No restriction is made on the order of the vertices in each cycle.
Enumerate the runs of vertices of L between the H visits. Symmetry of the
two tables permits fixing the order of the visited H rows. Evaluate each
injective column sum by subtracting one coincidence at a time.
"""

from functools import lru_cache
from itertools import product
from math import factorial, prod, perm

if not __debug__:
    raise RuntimeError("Run without -O")


def compositions(n, k):
    if k == 1:
        yield (n,)
    else:
        for i in range(n + 1):
            for a in compositions(n - i, k - 1):
                yield (i,) + a


def words(h, sgn):
    cols = [c for c in product((-1, 1), repeat=h) if prod(c) == sgn] + [(-1,) * h]
    N = len(cols)
    moment = [
        sum(prod(v for i, v in enumerate(c) if mask >> i & 1) for c in cols)
        for mask in range(1 << h)
    ]

    @lru_cache(None)
    def inject(labs):
        if not labs:
            return 1
        x = labs[0]
        rest = labs[1:]
        out = moment[x] * inject(rest)
        for i, y in enumerate(rest):
            out -= inject(tuple(sorted(rest[:i] + (x ^ y,) + rest[i + 1 :])))
        return out

    def signed(length):
        val = perm(N, length) // (2 * length)
        for t in range(1, min(h, length) + 1):
            low = length - t
            if low > N:
                continue
            total = 0
            for runs in compositions(low, t):
                factor = 1
                labels = []
                for i, r in enumerate(runs):
                    a, b = 1 << i, 1 << ((i + 1) % t)
                    if r == 0:
                        factor = -factor
                    elif r == 1:
                        labels.append(a ^ b)
                    else:
                        labels.extend((a, b))
                q = len(labels)
                total += factor * inject(tuple(sorted(labels))) * perm(N - q, low - q)
            assert (perm(h, t) * total) % (2 * t) == 0
            val += perm(h, t) * total // (2 * t)
        all_cycles = perm(N + h, length) // (2 * length)
        assert abs(val) <= all_cycles and (all_cycles - val) % 2 == 0
        return (all_cycles - val) // 2

    return signed


def main():
    for h in range(2, 9):
        a, b = words(h, 1), words(h, -1)
        r = h // 2
        top = 3 * (r + (h % 2))
        delta = 2 ** (h - 1) * factorial(h - 1) * factorial(r - 1)
        if h % 2:
            delta *= h * r
        for length in range(3, top):
            assert a(length) == b(length)
        x, y = a(top), b(top)
        print(
            "rows",
            h,
            "columns",
            2 ** (h - 1) + 1,
            "first",
            top,
            "b+",
            x,
            "b-",
            y,
            "difference",
            x - y,
        )
        assert x - y == delta
    print("all lengths through each first difference verified")


if __name__ == "__main__":
    main()
