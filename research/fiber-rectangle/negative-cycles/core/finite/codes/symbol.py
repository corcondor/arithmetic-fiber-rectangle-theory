"""The bracket polynomial as a finite-difference operator.

Sample a formal function  phi(s) = s + c_2 e s^2 + c_3 e^2 s^3 + ...  at s = 0,1,...,r.
Then  P_r(phi(0),...,phi(r)) = e^(r-1) S_r(c_2,...,c_r) + O(e^r),  and S_r is a
polynomial of weight r-1 (c_k has weight k-1).  This script checks the order for
random integer c and determines S_r by exact interpolation.
"""
from fractions import Fraction
from itertools import count
import random, sys
from jets import jets, order


def partitions(n, m=None):
    m = n if m is None else m
    if n == 0:
        yield ()
        return
    for k in range(min(n, m), 0, -1):
        for rest in partitions(n - k, k):
            yield (k,) + rest


def sample(r, c, K, b=5):
    """c: dict k -> c_k (k >= 2).  Returns the series of P_r."""
    Y = []
    for i in range(r + 1):
        ser = [0] * (K + 1)
        ser[0] = i
        for k, v in c.items():
            if k - 1 <= K:
                ser[k - 1] += v * i**k
        Y.append(ser)
    return jets(r, Y, K, b)[1][(r, 0, 0)]


def solve(rows, rhs):
    n = len(rows[0])
    M = [[Fraction(x) for x in row] + [Fraction(v)] for row, v in zip(rows, rhs)]
    piv = 0
    for col in range(n):
        p = next((i for i in range(piv, len(M)) if M[i][col] != 0), None)
        assert p is not None, "singular"
        M[piv], M[p] = M[p], M[piv]
        inv = 1 / M[piv][col]
        M[piv] = [x * inv for x in M[piv]]
        for i in range(len(M)):
            if i != piv and M[i][col] != 0:
                f = M[i][col]
                M[i] = [x - f * z for x, z in zip(M[i], M[piv])]
        piv += 1
    assert all(all(x == 0 for x in row) for row in M[piv:]), "inconsistent"
    return [M[i][n] for i in range(n)]


def symbol(r, rng, b=5):
    parts = list(partitions(r - 1))
    rows, rhs = [], []
    for _ in range(len(parts) + 3):
        c = {k: rng.randint(-9, 9) for k in range(2, r + 1)}
        f = sample(r, c, r - 1, b)
        assert order(f) is None or order(f) >= r - 1, (r, order(f))
        row = []
        for lam in parts:
            v = 1
            for part in lam:
                v *= c[part + 1]
            row.append(v)
        rows.append(row)
        rhs.append(f[r - 1])
    coef = solve(rows, rhs)
    assert all(x.denominator == 1 for x in coef)
    return parts, [int(x) for x in coef]


def catalan(k):
    from math import comb
    return comb(2 * k, k) // (k + 1)


if __name__ == "__main__":
    R = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    rng = random.Random(20270103)
    for r in range(2, R + 1):
        parts, coef = symbol(r, rng)
        val = 0
        for lam, cf in zip(parts, coef):
            t = cf
            for part in lam:
                t *= catalan(part)       # grid: c_k = Catalan(k-1)
            val += t
        print("r =", r, " order r-1 for all samples;  S_r at the grid (c_k = Catalan_(k-1)) =", val)
        for lam, cf in zip(parts, coef):
            name = "*".join("c%d" % (p + 1) for p in lam)
            print("     %-28s %d" % (name, cf))
        sys.stdout.flush()
