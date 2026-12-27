#!/usr/bin/env python3
"""Exact finite checks for exchange lifts and the degree-four rectangle theorem.

Run with Python 3.9+ (standard library only): python3 verify_rectangles.py
A column is a sign tuple modulo overall negation. In pair i the difference
of the two counts is h_i. We compare the signed sum's degree-four coefficients
A (h_i^4) and B_ij (h_i^2 h_j^2) with direct enumeration of row cycles.
Thus 2*c8^- has the opposite coefficients. For the product coordinates
p_i = a_i*b_i, the corresponding mixed coefficient of c8^- is -8*B_ij.
The examples are checks, not the proof of the maximum number of pairs.
"""
from collections import Counter
from itertools import combinations, permutations, product
from math import comb, prod


def require(ok, witness):
    if not ok:
        raise ArithmeticError(witness)


def normalized(col):
    return tuple(col[0] * x for x in col)


def permute(col, lift):
    rows, signs = lift
    return tuple(col[j] * sign for j, sign in zip(rows, signs))


def check_lifts(pairs, lifts):
    """Verify each generator, including both directions and all fixed types."""
    r, k = len(pairs[0][0]), len(pairs)
    require(len({normalized(x) for pair in pairs for x in pair}) == 2*k, pairs)
    require(len(lifts) == k, lifts)
    for i, (rows, signs) in enumerate(lifts):
        require(sorted(rows) == list(range(r)), rows)
        require(len(signs) == r and set(signs) <= {-1, 1}, signs)
        for j, pair in enumerate(pairs):
            for b, col in enumerate(pair):
                got = normalized(permute(col, lifts[i]))
                want = normalized(pair[b ^ (i == j)])
                require(got == want, (i, j, b, got, want))


def singletons(r):
    """Pair the columns having their sole minus in rows 2i and 2i+1."""
    cols = [tuple(-1 if u == v else 1 for u in range(r)) for v in range(r)]
    pairs = list(zip(cols[::2], cols[1::2]))
    lifts = []
    for i in range(len(pairs)):
        rows = list(range(r))
        rows[2*i], rows[2*i+1] = rows[2*i+1], rows[2*i]
        lifts.append((rows, (1,)*r))
    return pairs, lifts


def parallel(a, b):
    """Copies of the binary coordinate arrays for the two row blocks."""
    flip = (1,)*a + (-1,)*b
    pairs, lifts = [], []
    mask = [0]*(a+b)
    for start, size in [(0, a), (a, b)]:
        for bit in range((size & -size).bit_length()-1):
            x, rows = [1]*(a+b), list(range(a+b))
            for u in range(size):
                x[start+u] = -1 if u & (1 << bit) else 1
                rows[start+u] = start + (u ^ (1 << bit))
                mask[start+u] ^= 1 << bit
            pairs.append((tuple(x), tuple(t*d for t, d in zip(x, flip))))
            lifts.append((rows, (1,)*(a+b)))
    # Compose all previous row permutations and the common row-sign change.
    rows = [start + (u ^ mask[start+u])
            for start, size in [(0, a), (a, b)] for u in range(size)]
    pairs.append(((1,)*(a+b), flip))
    lifts.append((rows, flip))
    return pairs, lifts


def row_cycles(r):
    """Anchor at the smallest row and count each reversal once."""
    for a, b, c, d in combinations(range(r), 4):
        for p in ((a, b, c, d), (a, b, d, c), (a, c, b, d)):
            yield tuple(zip(p, p[1:]+p[:1]))


def quartic(pairs, cycles):
    """Expand the four edge factors. Column coincidences have degree <= 3."""
    r = len(pairs[0][0])
    edge = {}
    for u, v in combinations(range(r), 2):
        terms = [(i, (x[u]*x[v]-y[u]*y[v])//2)
                 for i, (x, y) in enumerate(pairs)]
        edge[u, v] = edge[v, u] = [(i, c) for i, c in terms if c]
    coeff = Counter()
    for cycle in cycles:
        for assignment in product(*(edge[e] for e in cycle)):
            key = tuple(sorted(i for i, _ in assignment))
            coeff[key] += prod(c for _, c in assignment)
    return {k: c for k, c in coeff.items() if c}


def rectangle(xy, zw, cycles):
    """Directly count c8^- on four labeled columns at each of four corners."""
    x, y = xy
    z, w = zw
    def count(cols):
        total = 0
        for p, q, s, t in permutations(cols):  # repeated types, distinct labels
            for (a, b), (_, c), (_, d), _ in cycles:
                total += p[a]*p[b]*q[b]*q[c]*s[c]*s[d]*t[d]*t[a] < 0
        return total
    return (count((x, y, z, w)) - count((x, y, z, z))
            - count((x, x, z, w)) + count((x, x, z, z)))


def parallel_B(a, b, x, y):
    p = [u*v for u, v in zip(x, y)]
    sa, sb = sum(p[:a]), sum(p[a:])
    U, V = (sa*sa-a)//2, (sb*sb-b)//2
    B = 2*(comb(b, 2)*U + comb(a, 2)*V + U*V)
    require(sa == 0 or sb == 0, (sa, sb))
    if sa == sb == 0:
        simple = a*b*(3-a-b)//2
    elif sa == 0:
        simple = a*(a-3)*comb(b, 2)
    else:
        simple = b*(b-3)*comb(a, 2)
    require(B == simple, (a, b, sa, sb, B, simple))
    return B


def check(name, system, A, mixed):
    pairs, lifts = system
    check_lifts(pairs, lifts)
    k, r = len(pairs), len(pairs[0][0])
    cycles = list(row_cycles(r))
    require(len(cycles) == 3*comb(r, 4), r)
    expected = {(i,)*4: A for i in range(k) if A}
    Bs = []
    for i, j in combinations(range(k), 2):
        B = mixed(pairs[i][0], pairs[j][0])
        Bs.append(B)
        if B:
            expected[i, i, j, j] = B
        got = rectangle(pairs[i], pairs[j], cycles)
        require(got == -8*B, (name, i, j, got, -8*B))
    got = quartic(pairs, cycles)
    require(got == expected, (name, got, expected))
    print(f"{name}: r={r} k={k} A={A} B={sorted(set(Bs))}")
    return k, all(Bs)


def main():
    for r in range(4, 15):
        B = 2*(r*r-11*r+27)
        k, nz = check("singletons", singletons(r), comb(r-2, 2), lambda x, y: B)
        require(k == r//2 and nz, r)
    for a, b in [(2, 2), (1, 4), (2, 4), (4, 4), (2, 12), (6, 8)]:
        k, nz = check(f"parallel {a}+{b}", parallel(a, b), comb(a, 2)*comb(b, 2),
                      lambda x, y: parallel_B(a, b, x, y))
        if a+b in (4, 5, 6, 8):
            require(k == (a+b)//2+1 and nz == (a+b != 5), (a, b))
    # The original four-row example has a different mixed coefficient.
    pairs = [((1, 1, 1, 1), (1, 1, -1, -1)), ((1, -1, -1, -1), (1, 1, 1, -1))]
    lifts = [((1, 0, 3, 2), (1, 1, -1, -1)), ((3, 2, 1, 0), (1, 1, 1, 1))]
    check("four-row example", (pairs, lifts), 1, lambda x, y: -3)
    print("PASS")


if __name__ == "__main__":
    main()
