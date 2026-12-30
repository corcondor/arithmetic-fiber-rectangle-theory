"""Direct comparison of two 13-vertex signings with the same three-row data."""

from collections import Counter
from itertools import combinations, product
from math import comb, factorial, prod
from tunnel import parity_table, coeff, statistics
from reduce import collapse

if not __debug__:
    raise RuntimeError("Run without -O")


def energy_census(a):
    n = len(a)
    hist = Counter()
    for s in product((-1, 1), repeat=n):
        e = -sum(a[i][j] * s[i] * s[j] for i, j in combinations(range(n), 2))
        hist[e] += 1
    return hist


def count(a):
    """Count all cycles by least vertex and a path DP in the remaining set."""
    n = len(a)
    f = [0] * (n + 1)
    for first in range(n - 2):
        states = {(1 << first, first): 1}
        for k in range(2, n - first + 1):
            nxt = Counter()
            for (mask, u), val in states.items():
                if not val:
                    continue
                for v in range(first + 1, n):
                    if mask >> v & 1:
                        continue
                    nxt[mask | 1 << v, v] += val * a[u][v]
            if k >= 3:
                f[k] += sum(val * a[u][first] for (mask, u), val in nxt.items())
            states = nxt
    out = {}
    for k in range(3, n + 1):
        total = comb(n, k) * factorial(k - 1) // 2
        assert f[k] % 2 == 0 and (total - f[k] // 2) % 2 == 0
        out[k] = (total - f[k] // 2) // 2
    return out


def triangles(a):
    """Obtain sixteen cross triangles and two core triangles without optimization."""
    N = len(a) - 4
    avail = set(combinations(range(4, 4 + N - 1), 2))
    tours = []
    for i in range(4):
        left = [j for j in range(4, 4 + N - 1) if a[i][j] == 1]
        right = [j for j in range(4, 4 + N - 1) if a[i][j] == -1]
        assert a[i][-1] == -1
        assert len(left) == len(right) == (N - 1) // 2
        meet = {}

        def augment(x, seen):
            for y in right:
                if y in seen or tuple(sorted((x, y))) not in avail:
                    continue
                seen.add(y)
                if y not in meet or augment(meet[y], seen):
                    meet[y] = x
                    return True
            return False

        if not all(augment(x, set()) for x in left):
            return None
        for y, x in meet.items():
            avail.remove(tuple(sorted((x, y))))
            tours.append(tuple(sorted((i, x, y))))
    return tours + [(0, 1, 2), (0, 3, len(a) - 1)]


def certify(a, ts):
    assert len({e for c in ts for e in combinations(c, 2)}) == 3 * len(ts)
    assert all(len(set(c)) == 3 and prod(a[i][j] for i, j in combinations(c, 2)) == -1 for c in ts)
    assert len(ts) == collapse(a, list(range(4)), routing=False).packing() == 18


def main():
    a, b = (parity_table(9, sign) for sign in (1, -1))
    for size in range(1, 4):
        for idx in combinations(range(4), size):

            def marginal(m):
                return Counter(tuple(m[i][j] for i in idx) for j in range(4, 13))

            assert marginal(a) == marginal(b)
    print(
        "fourth sums", *(sum(prod(m[i][j] for i in range(4)) for j in range(4, 13)) for m in (a, b))
    )
    assert statistics(a) == statistics(b) == (24, 120)
    print("row distance sum 24 negative rectangles 120")
    for sign, m in (("+", a), ("-", b)):
        hist = energy_census(m)
        assert min(hist) == -38 and hist[-38] == 20 and sorted(hist)[1] == -34
        print("sign", sign, "classical energy", -38, "degeneracy", 20, "ell", 20)
        ts = triangles(m)
        assert ts
        certify(m, ts)
        print("packing", len(ts), "triangles", " ".join("-".join(map(str, c)) for c in ts))
    x, y = count(a), count(b)
    print("length b_plus_table b_minus_table difference")
    for k in x:
        print(k, x[k], y[k], x[k] - y[k])
    assert all(x[k] == y[k] for k in (3, 4, 5)) and x[6] - y[6] == 48
    assert coeff(a) > coeff(b)
    print("ratio of ninth-order gaps", coeff(a) / coeff(b), f"{float(coeff(a) / coeff(b)):.10f}")
    print("all table comparisons passed")


if __name__ == "__main__":
    main()
