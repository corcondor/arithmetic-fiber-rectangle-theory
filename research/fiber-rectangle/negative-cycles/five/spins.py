"""Exact arithmetic for one hopping particle and for interacting spins.

The Hamiltonians are different. Energies in this check use J=1.
No assumption of finite-field Fourier transforms on measured data is made.
"""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, factorial

from partitions import negative

if not __debug__:
    raise RuntimeError("Run without -O")


def hopping(r):
    n = 5 * r
    spec = {2 * r - 1: 4, -3 * r - 1: 1, -1: n - 5}
    power = [sum(k**j * d for k, d in spec.items()) for j in range(4)]
    assert power[:3] == [n, 0, n * (n - 1)]
    assert power[3] == n * (r * r - 15 * r + 2)
    assert power[3] == 6 * (comb(n, 3) - 20 * r**3)
    if r == 3:
        # Directly apply the adjacency matrix, starting at each vertex.
        adjacency = [
            [0 if i == j else 1 - 2 * negative(r, (i, j)) for j in range(n)] for i in range(n)
        ]
        levels = list(spec)
        for v in range(n):
            z = [int(i == v) for i in range(n)]
            p = z[:]
            for j in range(3):
                assert n * z[v] == power[j]
                z = [sum(x * y for x, y in zip(row, z)) for row in adjacency]
                p = [
                    sum(x * y for x, y in zip(row, p)) - levels[j] * p[i]
                    for i, row in enumerate(adjacency)
                ]
            assert n * z[v] == power[3] and not any(p)
        # exp(-i pi S /2) on the diagonal. Store real and imaginary parts.
        phases = [(1, 0), (0, -1), (-1, 0), (0, 1)]
        a, b = (Q(sum(phases[e % 4][i] * d for e, d in spec.items()), n) for i in range(2))
        assert (a, b, a * a + b * b) == (Q(-1, 15), Q(2, 5), Q(37, 225))
        print("hopping n=15 pi/2 real", a, "imaginary", b, "return probability", a * a + b * b)
    return power[3] // n


def energy(m, r):
    return (5 * r + sum(m) ** 2 - 2 * sum(x * x for x in m)) // 2


def ground(r):
    states = [s for s in product((-1, 1), repeat=5) if abs(sum(s)) == 1]
    e0 = energy([r * x for x in states[0]], r)
    assert len(states) == 20 and (comb(5 * r, 2) + e0) == 8 * r * r
    if r == 3:
        # Direct spin energies, no use of the collective formula for evaluation.
        n = 5 * r
        pairs = [(1 - 2 * negative(r, (x, y)), x, y) for x, y in combinations(range(n), 2)]
        multiplicity = Counter()
        for spin in product((-1, 1), repeat=n):
            val = -sum(s * spin[x] * spin[y] for s, x, y in pairs)
            m = [sum(spin[i : i + r]) for i in range(0, n, r)]
            assert val == energy(m, r)
            multiplicity[val] += 1
        assert min(multiplicity) == e0 and multiplicity[e0] == 20
        gap0 = sorted(multiplicity)[1] - e0
        assert gap0 == 4
        print(
            "all",
            1 << n,
            "classical states   ground",
            e0,
            "multiplicity",
            multiplicity[e0],
            "next gap",
            gap0,
        )
    return states, e0


def coupling(r, signs, j, e0):
    """Sum all orders of the r spin flips via an exact recurrence."""
    m = [r * t for t in signs]
    value = Q(1)
    for i in range(1, r + 1):
        m[j] -= 2 * signs[j]
        cost = energy(m, r) - e0
        value *= r - i + 1
        if i < r:
            assert cost == 2 * i * (r - i)
            value /= cost
        else:
            assert cost == 0
    return value


def effective(r):
    states, e0 = ground(r)
    a = Q(r, 2 ** (r - 1) * factorial(r - 1))
    adjacency = []
    for s in states:
        adjacent = []
        for j in range(5):
            new = tuple(-x if i == j else x for i, x in enumerate(s))
            if new in states:
                adjacent.append(states.index(new))
                assert coupling(r, s, j, e0) == a
        assert len(adjacent) == 3
        adjacency.append(adjacent)
    # Direct second-order energy shift for every classical ground state.
    if r > 1:
        for s in states:
            c2 = Q(0)
            for j in range(5):
                m = [r * x for x in s]
                m[j] -= 2 * s[j]
                c2 -= Q(r, energy(m, r) - e0)
            assert c2 == -Q(3 * r, 2 * r - 2) - Q(2 * r, 6 * r - 2)
    else:
        # The Perron vector of the first-order matrix is uniform.
        # Second order now includes off-diagonal returns via |M|=3.
        for s in states:
            c2 = Q(0)
            for j in range(5):
                m = list(s)
                m[j] *= -1
                if tuple(m) in states:
                    continue
                back = sum(sum(x != y for x, y in zip(m, t)) == 1 for t in states)
                c2 -= Q(back, energy(m, 1) - e0)
            assert c2 == -2

    def step(vec):
        return [sum(vec[j] for j in row) for row in adjacency]

    # Check the minimal-polynomial relation and the first six moments.
    levels = {3: 1, 2: 4, 1: 5, -1: 5, -2: 4, -3: 1}
    traces = [0] * 6
    for j in range(20):
        v = [int(j == i) for i in range(20)]
        p = v[:]
        for i, t in enumerate(levels):
            traces[i] += v[j]
            v = step(v)
            p = [x - t * y for x, y in zip(step(p), p)]
        assert not any(p)
    assert traces == [sum(k**j * d for k, d in levels.items()) for j in range(6)]
    for i, j in combinations(range(5), 2):
        v = [Q(s[i] - s[j], 2) for s in states]
        assert step(v) == [2 * x for x in v]
        assert sum(x**2 for x in v) / 20 == Q(3, 5)
    v = [sum(s) for s in states]
    assert step(v) == [-3 * x for x in v]
    assert sum(x * x for x in v) == 20
    return e0, c2, a


if __name__ == "__main__":
    for r in (1, 3, 5, 9, 15):
        tri = hopping(r)
        e0, c2, a = effective(r)
        print(
            "r",
            r,
            "hop cubic",
            tri,
            "spin E0",
            e0,
            "spin quadratic",
            c2,
            "order",
            r,
            "gap coefficient",
            a,
        )
    print("contrast and uniform leading weights 3/5 1 at gap multiples 1 6")
