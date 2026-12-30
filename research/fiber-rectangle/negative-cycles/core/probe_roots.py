"""Exact finite switches. Use integer polynomials in t/(alpha-t).

At a given step all paths, including those from different overlaps, use
the same positive denominator. The coefficient test needs no root finder.
"""
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import lcm

from probes import orbit

if not __debug__:
    raise RuntimeError("Run without -O")


def multiply(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, p in enumerate(a):
        for j, q in enumerate(b):
            c[i + j] += p * q
    return c


def polynomial_family(n, u):
    scale = lcm(*range(1, n * n // 4 + 2 * u + 1))

    @cache
    def factor(step, cut, diff):
        # An extra common factor 'scale' clears all constant divisions.
        if step == n + 2:
            return [1]
        m = step - 1
        radius = min(m, n - m, u, n - u)
        a = m * (n - m) + u
        pairs = [(a + i, d) for i in range(-radius, radius + 1) for d in (-1, 1)]
        if diff:
            pairs.remove((cut, diff))
            f = [scale, scale]
        else:
            assert scale % cut == 0
            f = [scale // cut]
        for c, d in pairs:
            f = multiply(f, (c, c - d * u))
        return f

    def paths(shared):
        r = u - shared
        cap = (shared, r, r, n - u - r, 1, 1)
        dp = {(0,) * 6: [1]}
        for state in product(*(range(c + 1) for c in cap)):
            i, j, k, neither, a, b = state
            m = i + j + k + neither
            step = m + a + b
            if not step:
                continue
            cut = m * (n - m) + (a + b) * u
            cut += (1 - 2 * a) * (i + j) + (1 - 2 * b) * (i + k)
            total = []
            for h, v in enumerate(state):
                if v:
                    prev = dp[state[:h] + (v - 1,) + state[h + 1:]]
                    total.extend([0] * (len(prev) - len(total)))
                    for deg, z in enumerate(prev):
                        total[deg] += v * z
            dp[state] = multiply(total, factor(step, cut, a - b))
        return dp[cap]

    return [paths(i) for i in range(max(0, 2 * u - n), u + 1)]


def check_switches(n, u, print_root=False):
    row = polynomial_family(n, u)
    start = max(0, 2 * u - n)
    for i, (lo, hi) in enumerate(zip(row, row[1:]), start):
        assert len(hi) == len(lo)
        a = [x - y for x, y in zip(hi, lo)]
        nz = [c for c in a if c]
        if u == 1:
            assert a[0] == 0 and max(nz) < 0
            continue
        assert a[0] > 0 and nz[-1] < 0
        assert sum((x > 0) != (y > 0) for x, y in zip(nz, nz[1:])) == 1
        if n <= 6:
            for q in (0, 1, 3):
                t = Q(u * q, n * (q + 1))
                x, y = (sum(c * q**j for j, c in enumerate(poly)) for poly in (hi, lo))
                assert x * orbit(n, u, i, t)[0] == y * orbit(n, u, i + 1, t)[0]
        if print_root:
            unit = 10**9
            low, high = 0, unit
            while high - low > 1:
                p = (low + high) // 2
                val = sum(c * p**j * (unit - p)**(len(a) - j - 1) for j, c in enumerate(a))
                if val > 0:
                    low = p
                else:
                    high = p
            print("n", n, "u", u, "shared", i, "t in [", low * u, ",", high * u, "] /", n * unit)
    return len(row) - 1


def main():
    total = 0
    for n in range(3, 13):
        assert check_switches(n, 1) == 1
        count = sum(check_switches(n, u, n in (4, 8, 12) and u in (2, 3*n//4)) for u in range(2, n))
        total += count
        print("n", n, "one positive zero", count, "degree-one case negative")
    print("exact comparisons", total, "and 10 degree-one cases")


if __name__ == "__main__":
    main()
