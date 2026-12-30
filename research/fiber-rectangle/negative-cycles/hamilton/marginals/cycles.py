"""Independent cycle and run checks for the bipartite marginal-order theorem.
Original idea by Yuta Shibahara (corcondor). Joint research with AI.
Run with assertions enabled. Only the Python standard library is needed.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb, factorial, perm, prod


def packets(k, h, n, sign):
    part = [(1,) * (h-k+1) + t for t in product((1, -1), repeat=k-1)
            if prod(t) == sign]
    return part + [(1,) * h] * (n - len(part))


def vector(table):
    """Directly visit the labelled simple cycles in each length once."""
    h, n = len(table[0]), len(table)
    result = []
    for m in range(2, min(h, n)+1):
        negative = total = 0
        for rows in combinations(range(h), m):
            for tail in permutations(rows[1:]):
                order = (rows[0],) + tail
                if m > 2 and order[1] > order[-1]:
                    continue
                edge = [[v[order[i]] * v[order[i-1]] for v in table] for i in range(m)]
                for cols in permutations(range(n), m):
                    if m == 2 and cols[0] > cols[1]:
                        continue
                    value = 1
                    for i, x in enumerate(cols):
                        value *= edge[i][x]
                    negative += value < 0
                    total += 1
        assert 2*m*total == perm(h, m)*perm(n, m)
        result.append(negative)
    return tuple(result)


def exceptional():
    """Group every 5 by 6 multiset by row Gram matrix, then compare b10.

    The parity of the sign of each cycle is a linear function of the
    24 free bits of the sign table. Encode its full set of values as a
    bit vector, one bit per cycle. This uses no character-sum formulas.
    """
    base = [(1,) + t for t in product((1, -1), repeat=4)]
    pairs = list(combinations(range(5), 2))
    contributions = [sum((v[i] != v[j]) << (3*r) for r, (i, j) in enumerate(pairs))
                     for v in base]
    # Three bits per pair suffice for its Hamming distance in six columns.
    incidence = [[0]*5 for _ in range(6)]
    bit = 1
    for tail in permutations(range(1, 5)):
        if tail[0] > tail[-1]:
            continue
        rows = (0,) + tail
        for cols in permutations(range(6), 5):
            for i, col in enumerate(cols):
                incidence[col][rows[i-1]] |= bit
                incidence[col][rows[i]] |= bit
            bit <<= 1
    assert bit == 1 << 8640
    enc = []
    for masks in incidence:
        lookup = []
        for v in base:
            value = 0
            for x, mask in zip(v, masks):
                if x < 0:
                    value ^= mask
            lookup.append(value)
        enc.append(lookup)
    # Validate the independent incidence calculation on both packets.
    for sig in (1, -1):
        test = packets(4, 5, 6, sig)
        mask = 0
        for i, col in enumerate(test):
            mask ^= enc[i][base.index(col)]
        assert mask.bit_count() == vector(test)[-1]
    seen = {}
    counts = Counter()
    for cols in combinations_with_replacement(range(16), 6):
        gram = sum(contributions[c] for c in cols)
        value = 0
        for row, c in zip(enc, cols):
            value ^= row[c]
        negative = value.bit_count()
        assert seen.setdefault(gram, negative) == negative
        counts[gram] += 1
    assert sum(counts.values()) == comb(21, 6) == 54264
    print("5 x 6: tables, Gram matrices, nonsingleton fibres, largest fibre")
    print(sum(counts.values()), len(counts), sum(x > 1 for x in counts.values()),
          max(counts.values()))
    print("b10 constant on every fibre")


def runs(b):
    # Group compositions of b singleton rows by the number o of odd runs.
    for d in range(1, b+1):
        for o in range(1, d+1, 2):
            extra = b - 2*d + o
            if extra < 0:
                continue
            ways = comb(d, o) * 2**o * comb(extra//2+d-1, d-1)
            for i in range(d-o+1):
                t = (b+o)//2 + i
                u = b+d-t
                yield d, t, u, ways * comb(d-o, i)


def run_check(a, r):
    b = 2*a - 1
    # The choice of d among p gaps, and the unused labels, have
    # already contributed p!/d!, so p! is suppressed on both sides.
    direct = sum(Fraction(ways*(-1)**(t-1)*factorial(t-1)*perm(r, u), factorial(d))
                 for d, t, u, ways in runs(b))
    closed = Fraction(2*perm(r, b), b) + sum(
        factorial(v-1)*comb(b-1, 2*v-1)*perm(r, b-v) for v in range(1, a))
    assert direct == closed
    assert (direct > 0) == (r >= a)
    return direct


def main():
    for h, n in ((4, 4), (4, 5), (4, 6), (5, 6), (5, 7), (6, 6)):
        plus, minus = [vector(packets(4, h, n, sign)) for sign in (1, -1)]
        delta = tuple(x-y for x, y in zip(plus, minus))
        print(h, n, plus, minus, delta)
        assert delta[:2] == (0, 0)
        assert delta[2] == 24*perm(n-4, 2)*(h-3)
        if n == 6 and h >= 5:
            assert delta[3] == 0
        if h == n == 6:
            assert delta == (0, 0, 144, 0, -576)
            assert delta[-1] == -2*factorial(2)*factorial(3)**2*run_check(2, 2)
    exceptional()
    for a in range(2, 22):
        for r in (a-1, a, a+1, 2*a-1, 2*a, 10**9):
            run_check(a, r)
    print("Alternating runs: 120 checks, a = 2,...,21")


if __name__ == "__main__":
    main()
