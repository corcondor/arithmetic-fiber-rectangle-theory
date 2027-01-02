"""Full bit-string spectra at a fixed, linear or quadratic detuning.

All energies below are dimensionless. A=one-flip adjacency, D=diagonal
costs at unit coupling, R=row-block products. Diagonalize m D + k R - A
in both reversal parities, k=m*(1-eta). The reference classical energy
is independent of eta. See centre.pdf for the level count.
"""

from collections import Counter
from fractions import Fraction as Q
from math import isqrt
from spectrum import magnetization, labels, decimal, S, TOL
from tunnel import parity_table

if not __debug__:
    raise RuntimeError("Run without -O")


def cells(sgn):
    h = 4
    a = parity_table(9, sgn)
    n = len(a)
    whole = (1 << n) - 1
    val = []
    adj = []
    for u in range(1 << n):
        spin = [1 - 2 * (u >> i & 1) for i in range(n)]
        d = 38 - sum(spin[i] * spin[j] * a[i][j] for i in range(n) for j in range(i))
        r = sum(spin[i] * spin[j] * a[i][j] for i in range(h, n) for j in range(h))
        sector = 0
        if d == 0:
            assert r in (2, 0)
            sector = 1 if (u >> h) == 0 else -1
        else:
            assert d >= 4 and 2 * d + r >= 6
        val.append((d, r, sector))
        adj.append([u ^ (1 << i) for i in range(n)])
    c = labels(val)
    while True:
        f = labels((c[i], tuple(sorted(c[j] for j in a))) for i, a in enumerate(adj))
        if f == c:
            break
        c = f
    keys = [None] * (max(c) + 1)
    for i, x in enumerate(c):
        row = (val[i], c[whole ^ i], tuple(sorted(Counter(c[j] for j in adj[i]).items())))
        if keys[x] is None:
            keys[x] = row
        assert row == keys[x]
    data, flip, rows = zip(*keys)
    assert sum(d == 0 for d, r, s in data) == 4
    return data, flip, rows, Counter(c)


def trial(bundle, m, k, sign, observable=False):
    data, flip, rows, weights = bundle
    p, q = data.index((0, 2, 1)), data.index((0, 0, 1))
    high = [i for i, (d, r, s) in enumerate(data) if d]
    den = k.denominator
    cost = [m * d * den + r * k.numerator for d, r, s in data]
    x = [0] * len(cost)
    x[q] = S
    x[flip[q]] = sign * S

    def project():
        def feedback(i):
            return sum(c * x[j] for j, c in rows[i] if data[j][0])

        a, b = feedback(p), feedback(q)
        w = 2 * k.numerator * S + den * b
        x[p] = (isqrt(w * w + 8 * den**2 * S * (3 * S + a)) - w) // (4 * den)
        x[flip[p]] = sign * x[p]
        return -2 * x[p] - b

    z = project()
    for _ in range(200):
        y = x[:]
        for i in high:
            y[i] = sum(c * x[j] for j, c in rows[i]) * den * S // (cost[i] * S - den * z)
            if flip[i] < i:
                y[i] = sign * y[flip[i]]
            elif i == flip[i] and sign < 0:
                y[i] = 0
        x = y
        z = project()

        def res(i):
            return (cost[i] * S - den * z) * x[i] - den * S * sum(c * x[j] for j, c in rows[i])

        err = sum(weights[i] * res(i) ** 2 for i in range(len(x)))
        norm = sum(weights[i] * x[i] ** 2 for i in range(len(x)))
        if err * TOL**2 < norm * (S * den) ** 2:
            assert all(x[j] == sign * x[flip[j]] for j in range(len(x)))
            v = Q(z, S)
            if k == m // 2:
                assert m >= 16384 and -10 < m * (v - Q(1, TOL)) and m * (v + Q(1, TOL)) < -6
            else:
                assert 0 <= k <= 1 and m >= 16384
                assert -3 < v - Q(1, TOL) and v + Q(1, TOL) < Q(-3, 2)
            if observable:
                return v, magnetization(rows, weights, x)
            return v
    raise RuntimeError("residual")


def main():
    pairs = [cells(j) for j in (1, -1)]
    print("two full 8192-state matrices; cells", *(len(p[0]) for p in pairs))
    for kind, deg, lead, sq in (
        ("half", 2, -Q(1, 2520), 1),
        ("linear", 2, -Q(1, 120), 7),
        ("quadratic", 3, -Q(201, 19200), 6),
    ):
        prev = None
        for m in (16384, 262144, 4194304):
            k = {"half": Q(m, 2), "linear": Q(1), "quadratic": Q(1, m)}[kind]

            def obs(b):
                return (trial(b, m, k, 1) + trial(b, m, k, -1)) / 2

            r = (obs(pairs[0]) - obs(pairs[1])) * m ** (deg - 1) / lead
            tol = Q(2 * m ** (deg - 1), TOL) / abs(lead)
            assert r > tol
            lo, hi = sq * (r - tol) ** 2, sq * (r + tol) ** 2
            assert decimal(lo) == decimal(hi)
            err = max(abs(lo - 1), abs(hi - 1))
            assert prev is None or err < prev
            prev = err
            print(kind, "m", m, "ratio squared", decimal(lo))
        assert prev < Q(1, 10000)
    print("all three detuning regimes verified")


if __name__ == "__main__":
    main()
