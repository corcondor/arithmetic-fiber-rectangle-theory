"""Spin tunnelling on dense graphs with a distinguished set of twins.

The dynamic program uses cut sizes and actual field charges only.
It is independent of the position-density argument and limiting laws.
"""

from collections import Counter
from decimal import Decimal as D, localcontext
from fractions import Fraction as Q
from itertools import product
from math import factorial

from soliton import charges, PI

if not __debug__:
    raise RuntimeError("Run without -O")


def orbit(u, v, marks, kind, number):
    """Marked sites independent, adjacent to U only. Other sites form a
    clique (kind = 'C') or the complete bipartite graph on U and V ('B').
    Multiply each inverse cut by t(N-t), also by 1/2 on bipartite hosts.
    """
    m = len(marks)
    n = m + u + v
    scale = 1 if kind == "C" else 2
    assert kind in ("C", "B") and not sum(marks)
    c = Counter(marks)
    f = list(c)
    keys = {}
    info = []
    for state in product(*(range(c[k] + 1) for k in f)):
        prev = []
        for i, x in enumerate(state):
            if x:
                prev.append((x, keys[state[:i] + (x - 1,) + state[i + 1 :]]))
        keys[state] = len(info)
        info.append((sum(state), sum(x * y for x, y in zip(f, state)), prev))
    z = number(0)
    dp = [[z] * len(info) for j in range(v + 1)]
    for i in range(u + 1):
        for j in range(v + 1):
            prev_row = dp[j - 1]
            row = dp[j]
            cross = (i + j) * (u + v - i - j) if kind == "C" else i * (v - j) + j * (u - i)
            for k, (b, s, prev) in enumerate(info):
                t = i + j + b
                if not t:
                    row[0] = number(1)
                    continue
                val = i * row[k] + j * prev_row[k]
                for x, h in prev:
                    val += x * row[h]
                if t == n:
                    row[k] = val / n
                else:
                    cut = cross + b * (u - i) + (m - b) * i
                    assert cut + s > 0
                    row[k] = val * (n - t) / (scale * (cut + s))
    return row[-1]


def subset(u, v, marks, kind):
    """Keep every individual vertex. No orbit reduction."""
    m = len(marks)
    n = m + u + v
    w = marks + (0,) * (u + v)
    a = [0] * m + [1] * u + [2] * v
    edges = [
        (i, j)
        for i in range(n)
        for j in range(i)
        if (a[j] == 0 and a[i] == 1) or (a[j] >= 1 and (kind == "C" or a[j] != a[i]))
    ]
    paths = [Q(1)]
    for mask in range(1, 1 << n):
        ids = [j for j in range(n) if mask >> j & 1]
        k = len(ids)
        subtotal = sum(paths[mask ^ (1 << j)] for j in ids) / k
        if k < n:
            cut = sum((mask >> i ^ mask >> j) & 1 for i, j in edges)
            s = sum(w[i] for i in ids)
            subtotal *= Q(k * (n - k), (1 if kind == "C" else 2) * (cut + s))
        paths.append(subtotal)
    return paths[-1]


def ratio(n, h, u, kind, number):
    m = 2 ** (h - 1)
    v = n - m - u
    assert v >= 0
    p, r, z = (orbit(u, v, c, kind, number) for c in (charges(h, 1), charges(h, -1), (0,) * m))
    delta = m * factorial(h - 1) * factorial(h // 2 - 1)
    return n**h * (p - r) / (delta * z)


def free_energy(u, v):
    n = u + v
    p = orbit(u, v, (), "B", D)
    d = D(2 * u * v) / (n * (n - 1))
    z = (p.ln() + (n - 1) * (2 * d).ln()) / n
    assert z >= 0
    return z


def main():
    for u, v, kind in ((5, 2, "C"), (5, 2, "B"), (6, 3, "C"), (6, 3, "B")):
        for marks in ((0, 0), (2, -2)):
            assert orbit(u, v, marks, kind, Q) == subset(u, v, marks, kind)
    print("orbit DP and individual spin subsets agree on 8 graph and charge inputs")
    with localcontext() as ctx:
        ctx.prec = 48
        # Catalan's constant, only for comparison with limiting predictions.
        G = D("0.9159655941772190150546035149323841107741493742817")
        z2 = PI**2 / 6
        tests = (
            (1, -4 * (PI**2 + 8 * G)),
            (2, -4 * 3 * z2),
            (3, -4 * (PI**2 - 8 * G)),
            (4, -4 * z2),
        )
        for n in (35, 99, 259, 515):
            print("clique core and two probes, N", n)
            row = []
            for j, target in tests:
                u = (n - 2) * j // 4
                f = ratio(n, 2, u, "C", D)
                row.append(f)
                print(
                    "  fraction", j, "/4 degree", u, "scaled", f"{f:.9f}", "limit", f"{target:.9f}"
                )
                if n == 515:
                    assert abs(f / target - 1) < D("0.05")
            print("  Catalan estimate from the quarter pair", f"{(row[2] - row[0]) / 64:.9f}")
        last_error = None
        for n in (35, 67, 131, 259, 515):
            u = (n - 8) // 2
            f = ratio(n, 4, u, "C", D)
            target = 4 * 15 * PI**4 / 90
            print("four rows, half density at the probes", n, f"{f:.9f}", "limit", f"{target:.9f}")
            error = abs(f / target - 1)
            assert last_error is None or error < last_error
            if n == 259:
                assert D("0.15") < error < D("0.16")
            last_error = error
        assert last_error < D("0.10")
        for n in (33, 65, 129, 257, 513):
            f = ratio(n, 2, n // 2, "B", D) / 4
            print("balanced bipartite, density corrected", n, f"{f:.9f}", "limit", f"{-4 * z2:.9f}")
        assert abs(f / (-4 * z2) - 1) < D("0.03")
        for n in (32, 64, 128, 256, 512):
            a = free_energy(n // 2, n // 2)
            b = free_energy(n // 4, 3 * n // 4)
            print(
                "per-vertex log normalization, equal and unequal bipartitions",
                n,
                f"{a:.9f}",
                f"{b:.9f}",
            )
        assert a < b
    print("all comparisons passed")


if __name__ == "__main__":
    main()
