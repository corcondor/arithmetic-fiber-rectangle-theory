"""Recover simple signed cycle sums from induced-subgraph traces.

An independent finite-state word count checks every length at r=3.
All numbers are integers. A controlled return amplitude would need time
resolution and phase control in addition to the graph operations.
"""

from collections import Counter
from functools import lru_cache
from itertools import combinations_with_replacement
from math import comb, factorial, prod

if not __debug__:
    raise RuntimeError("Run without -O")


def traces(r):
    n = 5 * r
    sums = [0] * (n + 1)
    shapes = 0
    for a in combinations_with_replacement(range(r + 1), 5):
        shapes += 1
        k = sum(a)
        count = factorial(5) // prod(factorial(e) for e in Counter(a).values())
        count *= prod(comb(r, v) for v in a)
        # On class constants, S is diag(2a_i - 1) minus a matrix
        # whose every row is a. Each fictitious empty class adds -1.
        mat = [[int(i == j) for j in range(5)] for i in range(5)]
        for z in range(1, n + 1):
            col = [sum(a[i] * mat[i][j] for i in range(5)) for j in range(5)]
            mat = [[(2 * a[i] - 1) * mat[i][j] - col[j] for j in range(5)] for i in range(5)]
            if z >= max(k, 3):
                tr = sum(mat[i][i] for i in range(5)) + (k - 5) * (-1) ** z
                sums[z] += count * (-1) ** (z - k) * comb(n - k, z - k) * tr
    assert shapes == comb(r + 5, 5)
    out = {}
    for length in range(3, n + 1):
        assert sums[length] % (2 * length) == 0
        out[length] = sums[length] // (2 * length)
    return out


def word_count(r, length):
    # Anchor the first labelled vertex in class zero. Multiply by n.
    @lru_cache(None)
    def extend(left, prev):
        if 5 * r - sum(left) == length:
            return 1 if prev == 0 else -1
        val = 0
        for j, cnt in enumerate(left):
            if cnt:
                rest = list(left)
                rest[j] -= 1
                val += cnt * (1 if j == prev else -1) * extend(tuple(rest), j)
        return val

    value = 5 * r * extend((r - 1, r, r, r, r), 0)
    assert value % (2 * length) == 0
    return value // (2 * length)


def main():
    for r in (1, 3, 9):
        n = 5 * r
        values = traces(r)
        assert values[3] == comb(n, 3) - 20 * r**3
        for k, signed in values.items():
            h = comb(n, k) * factorial(k - 1) // 2
            assert abs(signed) <= h and (h - signed) % 2 == 0
            if r <= 3:
                assert signed == word_count(r, k)
                print(
                    n,
                    k,
                    "positive",
                    (h + signed) // 2,
                    "negative",
                    (h - signed) // 2,
                    "sum",
                    signed,
                )
        assert abs(2 * n * values[n]) <= 5 * 3**n * factorial(r) ** 5
        print("n", n, "shapes", comb(5 + r, 5), "tour sum", values[n])
    print("all trace checks passed")


if __name__ == "__main__":
    main()
