"""Exact N=8 endpoint and uniform polynomial certificate. Python 3.10+."""
from fractions import Fraction as Q
from math import factorial


def factor(q, degree):
    """Average over orders using the last element of each subset.
    Pass degree=None for evaluation at eta=1, otherwise truncate at degree.
    """
    n = len(q)
    assert sum(q) == 0
    d = degree or 0
    v = [[Q(1)] + [Q(0)] * d]
    for mask in range(1, 1 << n):
        t = mask.bit_count()
        indices = [i for i in range(n) if (mask >> i) & 1]
        a = [sum(v[mask ^ (1 << i)][j] for i in indices) / t
             for j in range(d + 1)]
        if t < n:
            r = Q(sum(q[i] for i in indices), t * (n - t))
            assert abs(r) < 1
            if degree is None:
                a[0] /= 1 + r
            else:
                for j in range(1, d + 1):
                    a[j] -= r * a[j - 1]
        v.append(a)
    assert not any(v[-1][1::2])
    return v[-1][::2] if degree is not None else v[-1][0]


if __name__ == '__main__':
    n = 8
    plus, minus = [4, -4] + [0] * 6, [2, -2] * 4
    P, M = factor(plus, None), factor(minus, None)
    p, m = factor(plus, 6), factor(minus, 6)
    assert p[:2] == m[:2]
    bounds = n**4 * (p[2] - m[2]), n**4 * (sum(p) - M)
    assert min(bounds) > 48
    A = Q(n, 2**(n-1)*factorial(n-1))
    V = sum(Q(1, 2*(n-1+x)) for x in plus) - sum(Q(1, 2*(n-1+x)) for x in minus)
    assert V == Q(192, 3*5*7*9*11)
    print("F+, F-", P, M)
    print("gamma+, gamma-", 2*A*P, 2*A*M)
    print("ratio", P/M)
    print("N^4 contrast", n**4*(P-M))
    print("Delta V", V)
    print("certificate endpoints", *bounds)
