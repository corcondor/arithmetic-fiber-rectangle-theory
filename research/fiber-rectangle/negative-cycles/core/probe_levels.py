"""Certified small-size gaps at and around the two-probe crossing.

All 64 spin states are included. Two parity blocks are formed before
testing positivity by exact integer elimination. No eigenvalue library.
"""
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from math import isqrt

from probes import orbit


def blocks(shared, scale, delta):
    """Matrix in units J/scale, with the energy of the aligned state removed."""
    n, u = 4, 3
    da = set(range(3))
    db = set(range(3 - shared, 6 - shared))
    assert shared in (2, 3) and len(da & db) == shared
    edges = [(i, j) for i in range(n) for j in range(i)]
    edges += [(4, j) for j in da] + [(5, j) for j in db]
    exchange = [0, 1, 2, 3, 5, 4]
    if shared == 2:
        exchange[:4] = [3, 1, 2, 0]

    def reflect(state):
        return 63 ^ sum(((state >> i) & 1) << exchange[i] for i in range(6))

    def diagonal(state):
        cut = sum((state >> i ^ state >> j) & 1 for i, j in edges)
        bias = ((state >> 4) & 1) - ((state >> 5) & 1)
        return 2 * (scale * cut - (scale * u - delta) * bias)

    for mask in range(64):
        assert reflect(reflect(mask)) == mask != reflect(mask)
        assert diagonal(reflect(mask)) == diagonal(mask)
    reps = [mask for mask in range(64) if mask < reflect(mask)]
    assert len(reps) == 32
    for parity in (1, -1):
        mat = [[0] * 32 for _ in reps]
        for i, mask in enumerate(reps):
            mat[i][i] = diagonal(mask)
            for site in range(6):
                other = mask ^ (1 << site)
                j = reps.index(min(other, reflect(other)))
                mat[i][j] -= 1 if reps[j] == other else parity
        assert mat == [list(row) for row in zip(*mat)]
        yield mat


def positive(mat, t):
    """Sylvester's criterion. Stop at the first nonpositive leading minor."""
    n = len(mat)
    a = [[v * t.denominator for v in row] for row in mat]
    for i in range(n):
        a[i][i] -= t.numerator
    prev = 1
    for k in range(n):
        p = a[k][k]
        if p <= 0:
            return False
        for i in range(k + 1, n):
            row = a[i]
            s = a[k][i]
            for j in range(i, n):
                row[j], rem = divmod(row[j] * p - s * a[k][j], prev)
                assert not rem
        prev = p
    return True


def first(mat, prec=90):
    hi = Q(min(row[i] for i, row in enumerate(mat)))
    lo = hi - 8
    assert positive(mat, lo) and not positive(mat, hi)
    for _ in range(prec):
        mid = (lo + hi) / 2
        if positive(mat, mid):
            lo = mid
        else:
            hi = mid
    return lo, hi


def gap(shared, scale, delta):
    matrices = list(blocks(shared, scale, delta))
    (l0, h0), (l1, h1) = map(first, matrices)
    assert h0 < l1
    # Deleting a single basis vector leaves no eigenvalues below h1.
    for mat in matrices:
        k = min(range(32), key=lambda j: mat[j][j])
        minor = [row[:k] + row[k + 1:] for j, row in enumerate(mat) if j != k]
        assert positive(minor, h1)
    return (l1 - h0) / scale, (h1 - l0) / scale


def leading(shared, scale, delta):
    core = Q(1, 12) * orbit(4, 3, shared, Q(0), core_only=True)
    if delta == 2 * scale:
        c = Q(1, 12) * orbit(4, 3, shared, Q(1, 4))[0] / 32 / scale**6
        return c, c
    if delta == -scale:
        c = 2 * core / scale**4
        return c, c
    assert delta in (-1, 0, 1)
    m = 10**24
    z = isqrt(m * m // 2)
    assert 2 * z**2 <= m**2 < 2 * (z + 1)**2
    bounds = [core * (1 - delta * Q(u, m)) / scale**4 for u in (z, z + 1)]
    return min(bounds), max(bounds)


def decimal(q):
    return Decimal(q.numerator) / q.denominator


def main():
    print("64 states, parity 32+32, two lowest levels certified by interlacing")
    print("shared detuning gap/leading at g=1/16,1/128,1/1024 (outward bounds)")
    for shared in (3, 2):
        for key in ("2", "g", "0", "-g", "-1"):
            parts = []
            for scale in (16, 128, 1024):
                delta = {"2": 2 * scale, "g": 1, "0": 0, "-g": -1, "-1": -scale}[key]
                lo, hi = gap(shared, scale, delta)
                low, high = leading(shared, scale, delta)
                x, y = lo / high, hi / low
                assert 0 < y - x < Q(1, 10**5)
                unit = 10**6
                a, b = (x * unit) // 1, -((-y * unit) // 1)
                parts.append(f"[{decimal(Q(a, unit)):.6f},{decimal(Q(b, unit)):.6f}]")
            print(shared, key, *parts)
            assert Q(99, 100) < x < y < Q(101, 100)
    print("30 enclosures passed")


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 30
        main()
