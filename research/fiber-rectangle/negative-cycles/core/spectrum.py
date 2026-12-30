"""Full hypercube Hamiltonians with rigorous a posteriori residual bounds.

No shortest flip sums are used in the eigensolver. Every iterate is
rational. Integer residuals bound the error after lifting to all 2**n
spin configurations. See soliton.pdf for isolation of the two levels.
"""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt
from reduce import example
from tunnel import parity_table

if not __debug__:
    raise RuntimeError("Run without -O")

S = 10**90
TOL = 10**70


def labels(keys):
    d = {}
    return [d.setdefault(key, len(d)) for key in keys]


def quotient(a, h):
    n = len(a)
    full = (1 << n) - 1
    pairs = [(i, j, a[i][j]) for i, j in combinations(range(n), 2)]
    energies = [
        -sum(v * (1 - 2 * (((u >> i) ^ (u >> j)) & 1)) for i, j, v in pairs)
        for u in range(full + 1)
    ]
    ground = min(energies)
    energy = [e - ground for e in energies]
    assert ground == -38
    assert energy.count(0) == (6 if h == 3 else 20)
    assert min(e for e in energy if e) == (2 if h == 3 else 4)

    def group(u):
        if energy[u]:
            return energy[u], 0
        if not (u >> h):
            return 0, h - (u & ((1 << h) - 1)).bit_count()
        assert u >> h == full >> h
        return 0, -(h - ((full ^ u) & ((1 << h) - 1)).bit_count())

    initial = [group(u) for u in range(full + 1)]
    adj = [[u ^ (1 << i) for i in range(n)] for u in range(full + 1)]
    cls = labels(initial)
    while True:
        new = labels((cls[u], tuple(sorted(cls[v] for v in row))) for u, row in enumerate(adj))
        if new == cls:
            break
        cls = new
    size = max(cls) + 1
    rows = [None] * size
    val = [None] * size
    inv = [None] * size
    weights = Counter(cls)
    for u, j in enumerate(cls):
        row = sorted(Counter(cls[v] for v in adj[u]).items())
        if rows[j] is None:
            rows[j], val[j], inv[j] = row, initial[u], cls[u ^ full]
        assert (rows[j], val[j], inv[j]) == (row, initial[u], cls[u ^ full])
    assert sum(weights.values()) == 1 << n
    assert sum(d == 0 for d, k in val) == (2 if h == 3 else 4)
    return rows, val, inv, weights


def magnetization(rows, weights, x):
    # Sum of Pauli X's on the entire bit-string space.
    norm = sum(weights[i] * xi**2 for i, xi in enumerate(x))
    total = sum(weights[i] * xi * sum(c * x[j] for j, c in rows[i]) for i, xi in enumerate(x))
    return Q(total, norm)


def solve(bundle, h, m, parity, observable=False):
    """Solve (mD - A) x = z x in one spin-inversion parity.

    S is the vector and scalar fixed-point denominator. Iteration only
    produces a trial vector. The final residual is checked without rounding.
    """
    rows, val, inv, weights = bundle
    high = [i for i, (d, k) in enumerate(val) if d]
    p = val.index((0, 1))
    if h == 4:
        q = val.index((0, 2))
    x = [0] * len(rows)
    z = 0
    x[p] = S
    x[inv[p]] = parity * S
    if h == 4:
        x[q] = isqrt(6 * S * S) // 3
        x[inv[q]] = parity * x[q]
        z = -3 * x[q]

    def exc(i):
        return sum(w * x[j] for j, w in rows[i] if val[j][0])

    for _ in range(250):
        nxt = x[:]
        for i in high:
            nxt[i] = sum(w * x[j] for j, w in rows[i]) * S // (m * val[i][0] * S - z)
        for i in high:
            if i < inv[i]:
                nxt[inv[i]] = parity * nxt[i]
            if i == inv[i] and parity < 0:
                nxt[i] = 0
        x = nxt
        u = exc(p)
        if h == 4:
            v = exc(q)
            x[q] = (isqrt(u * u + 12 * S * (2 * S + v)) - u) // 6
            x[inv[q]] = parity * x[q]
            z = -u - 3 * x[q]
        else:
            z = -u

        def residual(i):
            return (m * val[i][0] * S - z) * x[i] - S * sum(w * x[j] for j, w in rows[i])

        err = sum(weights[i] * residual(i) ** 2 for i in range(len(x)))
        norm = sum(weights[i] * x[i] ** 2 for i in range(len(x)))
        if err * TOL**2 < norm * S**2:
            assert all(x[inv[i]] == parity * x[i] for i in range(len(x)))
            if h == 4:
                # The next parity eigenvalue is >= -sqrt(2) - 169/(4m-26).
                assert m >= 128 and -3 * S + S // TOL < z < -2 * S - S // TOL
            else:
                # Check against the first two second-order bands, including
                # the common return via a single spin in the rigid block.
                scalar = Q(4, 2 * (8 - 1)) + Q(5, 2 * (8 + 1))
                assert m >= 1024 and 12**3 < 2 * m - 24
                assert abs(Q(z * m, S) + Q(7, 2) + scalar) + Q(m, TOL) < 1
            if observable:
                return Q(z, S), magnetization(rows, weights, x)
            return Q(z, S)
    raise AssertionError("residual target not met")


def decimal(x, k=12):
    num = round(x * 10**k)
    return str(num // 10**k) + "." + str(num % 10**k).zfill(k)


def main():
    for h, label, a, lead in (
        (3, "equal", example(3, 9), Q(248397816277895237, 61348149539143923456000)),
        (4, "equal", example(4, 9), Q(1, 1146880)),
        (4, "prod+", parity_table(9, 1), Q(5975048369, 3172538725171200)),
        (4, "prod-", parity_table(9, -1), Q(1403777108647, 781117489152000000)),
    ):
        bundle = quotient(a, h)
        power = 10 if h == 3 else 9
        print(
            "n",
            h + 9,
            label,
            "full",
            1 << (h + 9),
            "equitable cells",
            len(bundle[0]),
            "gap order",
            power,
        )
        prev = None
        for m in (1024, 4096, 16384) if h == 3 else (128, 512, 2048):
            even = solve(bundle, h, m, 1)
            odd = solve(bundle, h, m, -1)
            scaled = (odd - even) * m ** (power - 1)
            tol = Q(2 * m ** (power - 1), TOL)
            assert scaled > tol and tol / lead < Q(1, 10**24)
            assert round((scaled - tol) / lead * 10**12) == round((scaled + tol) / lead * 10**12)
            err = abs(scaled / lead - 1)
            if prev is not None:
                assert err < prev
            prev = err
            print("  g 1/" + str(m), "scaled gap / predicted", decimal(scaled / lead))
        assert err < Q(1, 100)
    print("every lifted eigenpair has relative residual below 1e-70 in units of Jg")
    print("all gap ratios are certified to the digits shown")


if __name__ == "__main__":
    main()
