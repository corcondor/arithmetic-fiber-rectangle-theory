"""Exact order identities for all labelled simple graphs through five sites.

Enumerate permutations and labelled edges, without the orbit
compression or the asymptotic assumptions in hosts.py.
"""

from fractions import Fraction as Q
from itertools import combinations, permutations
from math import factorial, prod


def verify(n):
    pairs = list(combinations(range(n), 2))
    orders = list(permutations(range(n)))
    connected = constant = two_body = 0
    checked = 0
    for mask in range(1 << len(pairs)):
        edges = [e for i, e in enumerate(pairs) if mask >> i & 1]
        nbr = [set() for _ in range(n)]
        for u, v in edges:
            nbr[u].add(v)
            nbr[v].add(u)
        paths = [
            (u, v, w)
            for v in range(n)
            for u, w in combinations(sorted(nbr[v]), 2)
            if w not in nbr[u]
        ]
        triangles = sum(
            1 for u, v, w in combinations(range(n), 3) if {u, w} <= nbr[v] and u in nbr[w]
        )
        # Connectivity is checked separately from the wedge condition.
        seen = {0}
        for _ in range(n - 1):
            seen |= set().union(*(nbr[u] for u in seen))
        conn = len(seen) == n
        connected += conn
        vals = set()
        neutral = derivative = pair = 0
        all_orders_positive = True
        for rank in orders:
            checked += 1
            q = [sum(1 if rank[v] > rank[u] else -1 for u in nbr[v]) for v in range(n)]
            B = sum((rank[u] - rank[v]) * (rank[w] - rank[v]) < 0 for u, v, w in paths)
            val = sum(t * t for t in q)
            vals.add(val)
            assert val == 2 * (len(edges) + triangles + len(paths)) - 4 * B
            cuts = [sum((rank[u] < t) != (rank[v] < t) for u, v in edges) for t in range(1, n)]
            all_orders_positive &= all(cuts)
            assert not conn or all(cuts)
            # Use nonuniform spacings and verify the identity before integration.
            x = [r * r for r in rank]
            assert sum(abs(x[i] - x[j]) for i, j in edges) == sum(
                (2 * t - 1) * c for t, c in enumerate(cuts, 1)
            )
            if not conn:
                continue
            # Differentiate an all-pairs perturbation C -> C+s t(n-t).
            # Independently integrate the mean distance of two distinct sites.
            weight = Q(1, prod(cuts))
            derivative += weight * sum(Q(t * (n - t), c) for t, c in enumerate(cuts, 1))
            neutral += weight
            y = [Q(0)]
            for c in cuts:
                y.append(y[-1] + Q(n, c))
            pair += weight * sum(abs(y[rank[i]] - y[rank[j]]) for i, j in pairs) / len(pairs)
        assert conn == all_orders_positive
        assert (len(vals) == 1) == (not paths)
        constant += len(vals) == 1
        two_body += conn and len(vals) == 1
        if conn:
            assert pair == Q(2, n - 1) * derivative
            edge_density = Q(len(edges), len(pairs))
            z = neutral * edge_density ** (n - 1) * factorial(n - 1) ** 2 / factorial(n)
            assert z >= 1 and ((z == 1) == (len(edges) == len(pairs)))
            assert (edge_density * pair / (2 * neutral)) ** (n - 1) >= z
    assert two_body == 1
    print(n, 1 << len(pairs), checked, connected, constant, two_body)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O")
    print("sites graphs orders connected constant_potential connected_constant")
    for n in range(2, 6):
        verify(n)
    print("wedge, cut, pair derivative and Jensen checks passed")


if __name__ == "__main__":
    main()
