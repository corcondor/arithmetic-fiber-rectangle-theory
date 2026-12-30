"""Verify the four lists in critical.pdf section 20 without the construction code.

Run python -B verify_bases.py in any directory, with explicit_bases.json
next to this file. Vertices and tour indices are zero based. Each tour
closes back to its first vertex. Flip i pairs with tours[i+1] XOR tours[0].
Only the Python standard library is needed. No tour enumeration is used.
"""

import json
from itertools import combinations
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run without -O")


def rank(rows):
    basis = {}
    for row in rows:
        while row:
            p = min(row)
            if p not in basis:
                basis[p] = row
                break
            row = row ^ basis[p]
    return len(basis)


def host(name, n):
    """Return the edges and known signings constant on all tours."""
    k = n // 2
    edges = set(combinations(range(n), 2))
    extra = []
    if name == "pair":
        edges = {(i, j) for i in range(k) for j in range(k, n)} | {(0, 1), (k, k + 1)}
    elif name == "half":
        edges = {(i, j) for i, j in edges if j >= k}
        # Each tour must alternate, so it uses no edge inside the last half.
        extra = [{e} for e in edges if e[0] >= k]
    elif name == "cut":
        # 0 and 1 separate A = {2,...,k} and B = {k+1,...,n-1}.
        # Each tour uses one 0-to-1 path on each side, hence k-2
        # internal edges in each and one edge from 1 into A.
        edges = {(i, j) for i, j in edges if (i, j) != (0, 1) and not 2 <= i <= k < j}
        extra = [
            {(i, j) for i, j in edges if 2 <= i < j <= k},
            {(i, j) for i, j in edges if k < i},
            {(1, j) for j in range(2, k + 1)},
        ]
    else:
        assert name == "complete"
    # Every tour meets a star twice and the entire graph n times.
    stars = [{e for e in edges if i in e} for i in range(n)]
    return edges, stars + [edges] + extra


def verify(item):
    name, n = item["host"], item["order"]
    edges, constant = host(name, n)
    tours = []
    for order in item["tours"]:
        assert sorted(order) == list(range(n))
        t = {tuple(sorted((order[i - 1], order[i]))) for i in range(n)}
        assert t <= edges and len(t) == n
        tours.append(t)
    rows = [t ^ tours[0] for t in tours[1:]]
    a = len(rows)
    # This upper bound needs only the constant signings described in host().
    assert all(v <= edges for v in constant)
    assert rank(constant) + a == len(edges)
    assert all(len(r & v) % 2 == 0 for r in rows for v in constant)
    # The supplied right inverse gives the matching lower bound.
    assert len(item["dual_flips"]) == a
    for i, flip in enumerate(item["dual_flips"]):
        w = set(map(tuple, flip))
        assert len(w) == len(flip) and w <= edges
        assert all(len(w & r) % 2 == (i == j) for j, r in enumerate(rows))
    assert rank(rows) == a
    # Decision queries must span the difference space. An all-negative
    # assignment exists precisely when the anchor is outside this space.
    indices = item["decision_indices"]
    assert all(0 <= i < len(tours) for i in indices)
    asks = [tours[i] for i in indices]
    all_negative_possible = any(len(v & tours[0]) % 2 for v in constant)
    assert all_negative_possible == (name == "cut")
    assert rank(asks + rows) == rank(asks) == len(asks) == a + all_negative_possible
    print(name, n, "edges", len(edges), "tours", len(tours), "decision", len(asks), "rank", a)
    return a * a


def main():
    items = json.loads(Path(__file__).with_name("explicit_bases.json").read_text("ascii"))
    assert [(d["host"], d["order"]) for d in items] == [
        ("pair", 10),
        ("cut", 14),
        ("half", 14),
        ("complete", 20),
    ]
    checks = sum(verify(d) for d in items)
    print("Kronecker entries", checks)
    print("all explicit certificates passed")


if __name__ == "__main__":
    main()
