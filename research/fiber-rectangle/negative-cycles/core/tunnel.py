"""Exact lowest-doublet coefficients of signed cliques with a rigid block.

Energy unit J. The applied field -g sum X acts on ALL vertices.
First evaluate one fixed shortest transition by summing its orders.
Then weight it by the sector ground vectors from degenerate perturbation.
"""

from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import factorial, prod
from reduce import example, check

if not __debug__:
    raise RuntimeError("Run without -O")


def parity_table(N, sign):
    """Eight columns of prescribed product, plus identical-row padding."""
    assert sign in (-1, 1) and N >= 9 and N % 2
    columns = [s for s in product((-1, 1), repeat=4) if prod(s) == sign]
    columns += [(-1,) * 4] + [v for _ in range((N - 9) // 2) for v in ((-1,) * 4, (1,) * 4)]
    a = [list(row) for row in example(4, N)]
    for j, col in enumerate(columns, 4):
        for i, t in enumerate(col):
            a[i][j] = a[j][i] = t
    return tuple(map(tuple, a))


def signs(h, k):
    return tuple(s for s in product((-1, 1), repeat=h) if s.count(1) == k)


def leading(N):
    return Q(N, 2 ** (N - 1) * factorial(N - 1))


@lru_cache(None)
def weight(b):
    """Memoize partial sums with identical b_j. Positive denominators."""
    N = len(b)
    assert sum(b) == 0
    vals = sorted(set(b))
    count = tuple(b.count(v) for v in vals)

    @lru_cache(None)
    def solve(left):
        if not any(left):
            return Q(1)
        total = Q(0)
        for j, x in enumerate(left):
            if x:
                a = list(left)
                a[j] -= 1
                total += x * solve(tuple(a))
        t = N - sum(left)
        if not t:
            return total
        cost = 2 * (t * (N - t) - sum(v * x for v, x in zip(vals, left)))
        assert cost > 0
        return total / cost

    return solve(count)


def coeff(a):
    """Four active spins, N rigid spins. Six shared classical states."""
    check(a)
    N = len(a) - 4
    assert min(-sum(row[4:]) for row in a[:4]) == max(-sum(row[4:]) for row in a[:4]) == 1
    profiles = []
    for s in signs(4, 2):
        profiles.append(tuple(sorted(sum(s[i] * a[i][j + 4] for i in range(4)) for j in range(N))))
    return sum(map(weight, profiles)) / 6


def steps(a, s, t):
    """Independent sum directly from bond signs and subsets of flips."""
    n = len(s)
    movers = tuple(i for i in range(n) if s[i] != t[i])
    full = (1 << len(movers)) - 1

    @lru_cache(None)
    def ways(mask):
        if not mask:
            return Q(1)
        z = sum(ways(mask ^ (1 << j)) for j in range(len(movers)) if (mask >> j) & 1)
        flip = {v for j, v in enumerate(movers) if (mask >> j) & 1}
        cost = 2 * sum(a[i][j] * s[i] * s[j] for i in flip for j in range(n) if j not in flip)
        if mask == full:
            assert cost == 0
            return z
        assert cost > 0
        return z / cost

    return ways(full)


def statistics(a):
    N = len(a) - 4
    d = [sum(x != y for x, y in zip(a[i][4:], a[j][4:])) for i, j in combinations(range(4), 2)]
    return sum(d), sum(v * (N - v) for v in d)


def single_order(N):
    """One row is swapped at a positive and a negative column."""
    x = Q(0)
    for i, j in combinations(range(1, N + 1), 2):
        for sign in (-1, 1):
            x += prod(Q(k * (N - k), k * (N - k) + 2 * sign) for k in range(i, j))
    return x / (N * (N - 1))


def main():
    N = 9
    even = example(3, N)
    u = signs(3, 1)[0]
    v = next(t for t in signs(3, 2) if sum(x != y for x, y in zip(u, t)) == 1)
    ce = 4 * steps(even, u + (1,) * N, v + (-1,) * N)
    print("n 12 order 10 coefficient", ce, "decimal", f"{float(ce):.12g}")
    for N in (9, 11, 15, 21, 41):
        base = leading(N)
        data = {
            "equal": example(4, N),
            "swap": example(4, N, True),
            "prod+": parity_table(N, 1),
            "prod-": parity_table(N, -1),
        }
        print("N", N, "base", base)
        values = {}
        for label, a in data.items():
            D, rect = statistics(a)
            val = coeff(a)
            values[label] = val
            if N == 9:
                direct = sum(steps(a, s + (1,) * N, s + (-1,) * N) for s in signs(4, 2)) / 6
                assert direct == val
                print("  coefficient", val)
            assert (val == base) == (rect == 0)
            harmonic = sum(Q(1, k) for k in range(1, N))
            assert val / base >= 1 + Q(4 * D, 3 * N * N * (N - 1)) * harmonic
            print(
                " ",
                label,
                "disagreements",
                D,
                "rectangles",
                rect,
                "ratio",
                f"{float(val / base):.12f}",
            )
        assert values["swap"] / base == single_order(N)
        assert statistics(data["prod+"]) == statistics(data["prod-"])
        assert values["prod+"] != values["prod-"]
    print("all shortest-path sums and rectangle inequalities verified")


if __name__ == "__main__":
    main()
