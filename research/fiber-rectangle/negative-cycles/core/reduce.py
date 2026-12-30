"""Exact reduction for sparse frustration in signed complete graphs.

All matrices use +1 and -1 off the diagonal and zero on it.
The exponential step uses the surviving signed multigraph. The original
graph remains unchanged. See threshold.pdf for the proof and complexity.
"""

from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb

if not __debug__:
    raise RuntimeError("Run without -O")


def check(s):
    n = len(s)
    assert n and all(len(row) == n for row in s)
    assert all(s[i][i] == 0 for i in range(n))
    assert all(s[i][j] == s[j][i] in (-1, 1) for i, j in combinations(range(n), 2))


def submatrix(s, idx):
    return tuple(tuple(s[i][j] for j in idx) for i in idx)


def star(s):
    """Make a star positive. Pick one in the fewest negative triangles."""
    n = len(s)
    best = comb(n, 2) + 1
    for v in range(n):
        spins = [s[v][i] if i != v else 1 for i in range(n)]
        f = sum(s[i][j] != spins[i] * spins[j] for i, j in combinations(range(n), 2))
        if f < best:
            best = f
            out = tuple(
                tuple(spins[i] * e * spins[j] for j, e in enumerate(row)) for i, row in enumerate(s)
            )
    return out


@dataclass(frozen=True)
class Core:
    """A signed clique, plus a hub joined by abs(b[i]) edges of one sign."""

    s: tuple
    b: tuple
    offset: int = 0

    def absorb(self):
        k = len(self.s)
        for i, value in enumerate(self.b):
            if abs(value) >= k - 1:
                others = [j for j in range(k) if j != i]
                sig = 1 if value >= 0 else -1
                b = tuple(self.b[j] + sig * self.s[i][j] for j in others)
                extra = sum((abs(self.b[j]) + 1 - abs(z)) // 2 for j, z in zip(others, b))
                return Core(submatrix(self.s, others), b, self.offset + extra).absorb()
        return self

    def frustration(self):
        k = len(self.s)

        def cost(x):
            a = sum(self.s[i][j] != x[i] * x[j] for i, j in combinations(range(k), 2))
            return a + sum(abs(y) for i, y in enumerate(self.b) if y * x[i] < 0)

        return self.offset + min(cost(x) for x in product((-1, 1), repeat=k))

    def packing(self):
        """DP over remaining edge multiplicities, with individual untouched copies."""
        k = len(self.s)
        pairs = list(combinations(range(k), 2)) + [(i, k) for i, v in enumerate(self.b) if v]
        m = {e: i for i, e in enumerate(pairs)}
        start = tuple(1 if j < k else abs(self.b[i]) for i, j in pairs)
        signs = [self.s[i][j] if j < k else (1 if self.b[i] > 0 else -1) for i, j in pairs]
        # After cancellation no digon is negative.
        use = [[] for _ in pairs]
        for u in range(k + 1):
            for size in range(2, k + 1 - u):
                for p in permutations(range(u + 1, k + 1), size):
                    if p[0] > p[-1]:
                        continue
                    a = (u,) + p
                    indices = [m.get(tuple(sorted(e))) for e in zip(a, a[1:] + a[:1])]
                    if None in indices or sum(signs[e] < 0 for e in indices) % 2 == 0:
                        continue
                    for e in indices:
                        use[e].append(indices)

        # Upper bounds on any residual packing come from a fixed best cut
        # of the full instance and the number of remaining edges.
        def unsatisfied(spins):
            return [i for i, (x, y) in enumerate(pairs) if spins[x] * spins[y] != signs[i]]

        blocked = min(
            (unsatisfied(x + (1,)) for x in product((-1, 1), repeat=k)),
            key=lambda z: sum(start[i] for i in z),
        )
        order = sorted(blocked, key=lambda e: (start[e], len(use[e])))
        for c in use:
            c.sort(key=len)

        @lru_cache(None)
        def rec(remaining):
            j = next((i for i in order if remaining[i] and use[i]), None)
            if j is None:
                return 0
            upper = min(sum(remaining[e] for e in blocked), sum(remaining) // 3)
            best = 0
            for c in use[j]:
                if all(remaining[e] for e in c):
                    x = list(remaining)
                    for e in c:
                        x[e] -= 1
                    best = max(best, 1 + rec(tuple(x)))
                    if best == upper:
                        return best
            left = list(remaining)
            left[j] = 0
            return max(best, rec(tuple(left)))

        return self.offset + rec(start)

    def values(self):
        return self.frustration(), self.packing()


def collapse(s, high, *, routing=True):
    """Return after cancelling opposite pairs, before absorbing vertices."""
    k = len(high)
    low = [v for v in range(len(s)) if v not in high]
    N = len(low)
    d = max((sum(s[i][j] < 0 for j in low) for i in low), default=0)
    if routing:
        if 2 * d + k > 2 * (N // 6) - 4:
            raise ValueError("The sufficient routing condition does not hold")
    negative = sum(s[i][j] < 0 for i, j in combinations(low, 2))
    b = tuple(sum(s[i][j] for j in low) for i in high)
    return Core(submatrix(s, high), b, negative + sum((N - abs(v)) // 2 for v in b))


def reduce_graph(s):
    """If reduction is unnecessary or unavailable, fall back to the whole input."""
    check(s)
    s = star(s)
    n = len(s)
    low = set(range(n))
    high = []
    while len(high) < n / 8:
        d, v = max((sum(s[i][j] < 0 for j in low), i) for i in low)
        if 2 * d + len(high) <= 2 * (len(low) // 6) - 4:
            return collapse(s, high).absorb()
        low.remove(v)
        high.append(v)
    return Core(s, (0,) * n)


def example(h, N, swap=False):
    """All internal signs negative on h, positive on N. Margins are -1."""
    assert N % 2 == 1 and h >= 1 and N >= 3
    n = h + N
    s = [[0] * n for _ in range(n)]
    for i, j in combinations(range(n), 2):
        if j < h:
            one = -1
        elif i >= h:
            one = 1
        else:
            x = j - h
            one = 1 if x < N // 2 else -1
            if swap and i == 0 and x in (0, N // 2):
                one = -one
        s[i][j] = s[j][i] = one
    return tuple(map(tuple, s))
