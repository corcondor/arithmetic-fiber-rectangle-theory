"""Check finite rank multiplication against a direct average over ordered positions."""
from fractions import Fraction as Q
from itertools import permutations
from math import perm
from collections import defaultdict


def direct(n, c, h):
    b = len(c)
    total = [Q(0)]*(h+1)
    for order in permutations(range(1, n+1), b):
        y = [1]+[0]*h
        for t in range(1, n):
            v = Q(n*sum(c[i] for i, a in enumerate(order) if a <= t)
                  -t*sum(c), t*(n-t))
            for j in range(1, h+1):
                y[j] += v*y[j-1]
        for j, a in enumerate(y):
            total[j] += a
    return [z/perm(n, b) for z in total]


def down(n, i):
    return Q(n**i, perm(n, i))


def rank(n, c, h):
    b = len(c)
    data = []
    for mask in range(1 << b):
        cc = sum(x for i, x in enumerate(c) if mask >> i & 1)
        nc = [(mask | 1 << i, x) for i, x in enumerate(c) if not mask >> i & 1]
        l = mask.bit_count()
        data.append((cc, nc, l, down(n, l)))
    y = [defaultdict(Q) for _ in range(h+1)]
    y[0][0] = Q(1)
    # Ascending j implements a geometric series, including repeated visits.
    for t in range(1, n):
        for j in range(1, h+1):
            for mask, val in y[j-1].items():
                if not val:
                    continue
                v = val/(t*(n-t))
                cc, nc, l, _ = data[mask]
                assert l <= t
                y[j][mask] += (n*cc-t*sum(c))*v
                if l < t:
                    for i, x in nc:
                        y[j][i] += v*(t-l)*x
    return [sum(v*data[a][3] for a, v in row.items()) for row in y]


def power_test(n, h):
    # With replacement from one empirical sample, compare the binomial
    # expansion with enumeration of equality patterns by ordered blocks.
    from itertools import product
    from math import comb
    for l in range(1, h//2+1):
        a = Q()
        for i in range(1, l+1):
            grouped = defaultdict(int)
            for seq in product(range(n), repeat=i):
                w = tuple(sorted((seq.count(j) for j in set(seq)), reverse=True))
                grouped[w] += 1
            v = sum(t*rank(n, c, h)[h] for c, t in grouped.items())
            a += (-1)**(l-i)*Q(comb(l, i), n**i)*v
        assert a > 0
        print("empirical", n, h, l, a)


if __name__ == "__main__":
    for n, c in [(3, (1,)), (4, (1, -1)), (5, (1, 2, -2)),
                 (6, (0, -1, -1, 3)), (7, (1, 1, 1))]:
        a = direct(n, c, 10)
        assert a == rank(n, c, 10)
        assert a[1::2] == [0]*5
        if n > len(c)+1:
            assert rank(n, c+(0,), 10) == a
        print("coefficient of degree ten", n, c, a[10])
    for n in range(3, 10):
        for b in range(1, n):
            for r in range(1, b+1):
                from math import comb
                u = sum(Q(comb(b-r, j)*perm(r+j-1, j), n**j)*down(n, r+j)
                        for j in range(b-r+1))
                assert u == Q(n**r, perm(n-b+r, r))
    print("terminal y-basis factors verified for 3 <= N <= 9")
    power_test(6, 10)
    print("PASS")
