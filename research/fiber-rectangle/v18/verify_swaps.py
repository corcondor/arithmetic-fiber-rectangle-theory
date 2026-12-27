#!/usr/bin/env python3
"""Exact finite checks for independent swaps and the five-row separation.

Requires only Python 3.9+ and the standard library.  Run with
    python3 verify_swaps.py

A signing is specified by distinct column types, each a tuple of row signs.
Copies of a type remain different vertices.  The reference counts below are
obtained directly from simple undirected cycles, without using moment formulas,
the exchange criterion or inclusion-exclusion to compute any kernel entry.
No floating-point arithmetic and no external inputs are used.
"""

from itertools import combinations_with_replacement, permutations, product
from math import comb, prod


FOUR = (
    (1, 1, 1, 1),    # A
    (1, 1, -1, -1),  # B
    (1, -1, -1, -1), # C
    (1, 1, 1, -1),   # D
)

# Rows, written as (A, B, C, D, E).
FIVE = tuple(zip(
    (1,  1, 1,  1,  1),
    (1, -1, 1,  1,  1),
    (1, -1, 1, -1, -1),
    (1, -1, -1, 1, -1),
    (1, -1, -1, -1, 1),
))


def require(condition, witness):
    """Keep all checks active even when Python is run with -O."""
    if not condition:
        raise ArithmeticError(witness)


def histograms(size, total):
    """All weak compositions, including zero multiplicities."""
    for labels in combinations_with_replacement(range(size), total):
        yield tuple(labels.count(i) for i in range(size))


def signed_row_lift(columns, perm):
    """Return a signed row permutation inducing perm up to column signs."""
    r = len(columns[0])
    for rows in permutations(range(r)):
        # A simultaneous negation of every row is absorbed into column signs.
        for tail in product((1, -1), repeat=r - 1):
            signs = (1,) + tail
            for col, target in zip(columns, perm):
                factor = col[rows[0]] * columns[target][0]
                if any(signs[i] * col[j] != factor * columns[target][i]
                       for i, j in enumerate(rows)):
                    break
            else:
                return rows, signs
    return None


def traversals(r, k):
    """All undirected 2k-cycles using k specified, labeled columns once."""
    # Start at column 0 and choose the orientation by its two row neighbors.
    # This also works when k=2.  Only row labels, not column types, are sorted.
    orders = [(0,) + tail for tail in permutations(range(1, k))]
    for rows in permutations(range(r), k):
        if rows[0] < rows[-1]:
            for order in orders:
                yield tuple((col, rows[i - 1], rows[i])
                            for i, col in enumerate(order))


def kernels(columns):
    """Compute H_k(nu) by multiplying the edge signs on each labeled cycle."""
    r, size = len(columns[0]), len(columns)
    result = {}
    for k in range(2, r + 1):
        tours = list(traversals(r, k))
        expected_tours = prod(range(r - k + 1, r + 1)) * prod(range(1, k)) // 2
        require(len(tours) == expected_tours, (r, k, len(tours)))
        table = {}
        for nu in histograms(size, k):
            cols = [c for c, count in zip(columns, nu) for _ in range(count)]
            negative = 0
            for tour in tours:
                sign = 1
                for index, a, b in tour:
                    col = cols[index]
                    sign *= col[a] * col[b]
                negative += sign < 0
            table[nu] = negative
        require(len(table) == comb(k + size - 1, k), (r, k, len(table)))
        result[k] = table
    return result


def invariant(table, perm):
    for k, layer in table.items():
        for nu, count in layer.items():
            other = tuple(nu[i] for i in perm)
            require(count == layer[other], (k, nu, count, other, layer[other]))


def vector(table, multiplicities):
    """Sum the contributions of the k-element subsets of columns."""
    return tuple(sum(count * prod(comb(a, b) for a, b in zip(multiplicities, nu))
                     for nu, count in layer.items() if count)
                 for layer in table.values())


def formula4(a, b, c, d):
    m, ell = a + b, c + d
    n = m + ell
    p, q = a * b, c * d
    x = 4 * (p + q) + 3 * m * ell
    y = 2 * (n - 2) * x - 8 * (ell * p + m * q)
    z = 6 * m * ell * (n - 2) * (n - 3) + 8 * (
        (m*m - ell*ell - 4*m + ell + 5) * p
        + (ell*ell - m*m - 4*ell + m + 5) * q
        - p*p + 3*p*q - q*q
    )
    return x, y, z


def check_four():
    table = kernels(FOUR)
    for perm in [(1, 0, 2, 3), (0, 1, 3, 2)]:
        require(signed_row_lift(FOUR, perm) is not None, perm)
        invariant(table, perm)
    h = table[4]
    corners = [h[nu] for nu in [(1, 1, 1, 1), (1, 1, 2, 0),
                                (2, 0, 1, 1), (2, 0, 2, 0)]]
    require(corners == [40, 32, 32, 48], corners)
    require(corners[0] - corners[1] - corners[2] + corners[3] == 24, corners)
    # The two sides have total degree at most four. The simplex |m|<=4
    # already determines them by multivariate binomial interpolation.
    tested = 0
    for n in range(13):
        for counts in histograms(4, n):
            got = vector(table, counts)
            require(got == formula4(*counts), (counts, got, formula4(*counts)))
            tested += 1
    print("r=4: both lifts and both kernel symmetries verified")
    print("r=4: c8 corners", corners, "mixed difference 24")
    print("r=4: exact formulas match all", tested, "histograms with n<=12")


def check_five():
    table = kernels(FIVE)
    swap = (1, 0, 2, 3, 4)
    require(signed_row_lift(FIVE, swap) is None, "unexpected lift")
    invariant(table, swap)
    counts = (1, 2, 3, 4, 5)
    other = tuple(counts[i] for i in swap)
    v = vector(table, counts)
    require(v == vector(table, other), (counts, other))
    print("r=5: no signed row lift for A<->B")
    print("r=5: all kernels invariant, sizes", [len(x) for x in table.values()])
    print("r=5: common vector for", counts, "and", other, "is", v)


if __name__ == "__main__":
    check_four()
    check_five()
    print("PASS")
