"""Exact number of unrestricted Hamilton sign phase queries on small complete graphs.

Reachable frequencies after t calls are the t-fold binary sumset of the
translated tour set. Work with its indicator and exact integer Walsh
convolution. The code does not use the ladder construction.
"""

from itertools import combinations, permutations
from math import factorial


def translated(n):
    # An even-degree graph is fixed by the edges off vertex 0. Its size
    # parity is the sum of those bits since the degree at 0 is even.
    # Delete also the last bit for even-cardinality differences.
    dim = n * (n - 3) // 2
    bit = {e: (1 << i) % (1 << dim) for i, e in enumerate(combinations(range(1, n), 2))}
    paths = []
    for tail in permutations(range(1, n)):
        if tail[0] < tail[-1]:
            paths.append(sum(bit[tuple(sorted(e))] for e in zip(tail, tail[1:])))
    assert len(set(paths)) == len(paths) == factorial(n - 1) // 2
    return [t ^ paths[0] for t in paths]


def walsh(values):
    h = 1
    while h < len(values):
        for i in range(0, len(values), 2 * h):
            for j in range(i, i + h):
                x, y = values[j], values[j + h]
                values[j], values[j + h] = x + y, x - y
        h *= 2


def counts(n):
    base = translated(n)
    size = 1 << (n * (n - 3) // 2)
    if n == 3:
        return [1]
    freq = [0] * size
    for t in base:
        freq[t] = 1
    out = [1, len(base)]
    walsh(freq)
    values = freq[:]
    while out[-1] < size:
        for j, v in enumerate(freq):
            values[j] *= v
        walsh(values)
        # N times the convolution of the translated tours with the
        # indicator of the current support. Threshold only after inversion.
        assert sum(values) == size * len(base) * out[-1]
        assert all(x >= 0 and x % size == 0 for x in values)
        values = [int(bool(v)) for v in values]
        assert sum(values) > out[-1]
        out.append(sum(values))
        if out[-1] < size:
            walsh(values)
    if n <= 7:
        # An independent direct sumset expansion for the smaller orders.
        seen = {0}
        for count in out[1:]:
            seen = {x ^ y for x in seen for y in base}
            assert len(seen) == count
    return out


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    for order in range(3, 9):
        sizes = counts(order)
        print("K", order, "support sizes", *sizes, "queries", len(sizes) - 1, flush=True)
