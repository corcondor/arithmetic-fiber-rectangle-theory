"""Response of the low-energy centre to the highest row character.

No diagonalisation is used to evaluate the exact finite differences.
Full-space residuals then test them at small nonzero transverse fields.
"""

from fractions import Fraction as Q
from itertools import product
from math import factorial, prod
from spectrum import quotient, solve, TOL, decimal
from tunnel import signs

if not __debug__:
    raise RuntimeError("Run without -O")


def parity(h, N, target, uneven=False):
    cols = [s for s in product((-1, 1), repeat=h) if prod(s) == target]
    cols += [(-1,) * h]
    assert len(cols) <= N and N % 2
    for i in range((N - len(cols)) // 2):
        c = tuple(1 - 2 * int(uneven and ((i + 1) >> j) & 1) for j in range(h))
        cols += [c, tuple(-u for u in c)]
    assert len(cols) == N and set(map(sum, zip(*cols))) == {-1}
    return cols


def graph(cols):
    h = len(cols[0])
    n = len(cols) + h
    a = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i):
            a[i][j] = a[j][i] = -1 if i < h else 1 if j >= h else cols[i - h][j]
    return tuple(map(tuple, a))


def returns(s, cols, alpha=Q(1), power=1):
    z = len(cols) - 1
    return sum(1 / (2 * (z + alpha * sum(x * y for x, y in zip(s, c)))) ** power for c in cols)


def shift(h, N, alpha=Q(1)):
    a = h // 2
    return (
        (-1) ** a
        * 2 ** (h - 1)
        * factorial(h)
        * alpha**h
        / prod(N - 1 + alpha * (2 * j - h) for j in range(h + 1))
    )


def bias(cols):
    h = len(cols[0])
    assert h % 2 == 0

    def average(layer):
        states = signs(h, layer)
        return sum(returns(s, cols) for s in states) / len(states)

    return Q(1, 4) + (average(h // 2) - average(h // 2 - 1)) / 2


def actual(h, N, uneven=False):
    p, m = [parity(h, N, i, uneven) for i in (1, -1)]
    a = h // 2
    c = shift(h, N)
    weak = shift(h, N, Q(1, 2))
    v = signs(h, a)
    for s in v:
        assert returns(s, p) - returns(s, m) == c
        assert returns(s, p, Q(1, 2)) - returns(s, m, Q(1, 2)) == weak
    if h % 2:
        return (-c, -weak)
    w = signs(h, a - 1)
    for t in w:
        assert returns(t, p) - returns(t, m) == -c
    d, e = bias(p), bias(m)
    assert d - e == c and min(d, e) > 0
    # Check the energy derivative and every three-step cross return.
    if h <= 6:

        def path(s, t, b):
            def cost(s, u):
                return 2 * (N - 1 + sum(x * y for x, y in zip(s, u)))

            return sum(Q(1, cost(s, u) * cost(t, u)) for u in b)

        for s in v:
            for t in w:
                if sum(x != y for x, y in zip(s, t)) == 1:
                    assert path(s, t, p) == path(s, t, m)
        assert sum(returns(s, p, power=2) - returns(s, m, power=2) for s in v) / len(v) == -sum(
            returns(t, p, power=2) - returns(t, m, power=2) for t in w
        ) / len(w)
    return (-c * (d + e) / 2, -weak)


def direct(h, N):
    # Numerical trial vectors and exact residual intervals for BOTH signs.
    # For even h compare the square to eliminate sqrt(a(a+1)).
    pair = [quotient(graph(parity(h, N, sgn)), h) for sgn in (1, -1)]
    lead = actual(h, N)[0]
    order = 2 if h % 2 else 3
    prev = None
    for m in (1024, 16384, 262144, 4194304):

        def centre(q):
            return (solve(q, h, m, 1) + solve(q, h, m, -1)) / 2

        obs = (centre(pair[0]) - centre(pair[1])) * m ** (order - 1)
        ratio = obs / lead
        tol = Q(2 * m ** (order - 1), TOL) / abs(lead)
        assert ratio > tol
        if h % 2:
            lo, hi = ratio - tol, ratio + tol
        else:
            lo, hi = 6 * (ratio - tol) ** 2, 6 * (ratio + tol) ** 2
        assert decimal(lo) == decimal(hi)
        err = max(abs(lo - 1), abs(hi - 1))
        assert prev is None or err < prev
        print("h", h, "m", m, ("ratio" if h % 2 else "ratio squared"), decimal(lo))
        prev = err
    assert err < Q(1, 100000)


def main():
    for h in range(2, 9):
        N = max(9, 2 * h + 1, 2 ** (h - 1) + 1)
        lead, weak = actual(h, N)
        print(
            "h",
            h,
            "N",
            N,
            ("quadratic" if h % 2 else "cubic times sqrt(a(a+1))"),
            lead,
            "half coupling quadratic",
            weak,
        )
        actual(h, N + 6, True)
    for z in (1, -1):
        print("h 4 sign", z, "bias", bias(parity(4, 9, z)))
    for h in (3, 4):
        direct(h, 9)
    print("all field response tests passed")


if __name__ == "__main__":
    main()
