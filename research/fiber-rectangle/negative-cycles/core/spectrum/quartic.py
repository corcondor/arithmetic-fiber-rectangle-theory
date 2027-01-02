"""Independently count points, phases, field norms, and collisions at 41.
Original research questions by Yuta Shibahara (corcondor).
Joint research by Yuta Shibahara and AI. Python 3.10+ and NumPy.
Only integer identities are used for pass/fail. No field data downloads.
"""

from math import isqrt
from itertools import product
import numpy as np

if not __debug__:
    raise RuntimeError("Keep assertions enabled")
p = 41


def eta(a):
    r = pow(a, (p - 1) // 2, p)
    return -1 if r == p - 1 else r


g = next(a for a in range(2, p) if pow(a, 20, p) != 1 and pow(a, 8, p) != 1)
logs = {pow(g, i, p): i for i in range(p - 1)}
assert len(logs) == p - 1


def mul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def jacobi():
    units = [(1, 0), (0, 1), (-1, 0), (0, -1)]
    js = []
    for i, j in [(1, 1), (1, 2)]:
        w = [units[(i * logs[r] + j * logs[1 - r + p]) % 4] for r in range(2, p)]
        js.append(tuple(map(sum, zip(*w))))
    assert js[0] == js[1] and js[0][0] == -5 and abs(js[0][1]) == 4
    print("primitive root", g, "quartic Jacobi sums", js)
    return js[0]


class Field:
    # x^2-3 and x^4-3 are irreducible by adjoining two successive square
    # roots: the first has norm -3, nonsquare in F_41. The cubic has no root.
    def __init__(self, d):
        self.d = d
        self.q = p**d
        assert d in (1, 2, 3, 4)
        self.relation = [p - 1, p - 1] if d == 3 else [3]
        self.traces = [3, 0, p - 2] if d == 3 else [d] + [0] * (d - 1)

    def split(self, x):
        return [(x // p**i) % p for i in range(self.d)]

    def pack(self, x):
        return sum(a * p**i for i, a in enumerate(x))

    def times(self, x, y):
        d = self.d
        w = [0] * (2 * d - 1)
        for i, a in enumerate(x):
            for j, b in enumerate(y):
                w[i + j] = w[i + j] + a * b
        for k in range(2 * d - 2, d - 1, -1):
            for j, c in enumerate(self.relation):
                w[k - d + j] = w[k - d + j] + c * (w[k] % p)
        return [t % p for t in w[:d]]

    def power(self, x, n):
        v = self.split(1)
        while n:
            if n & 1:
                v = self.times(v, x)
            x = self.times(x, x)
            n //= 2
        return self.pack(v)

    def tr(self, x):
        return sum(a * t for a, t in zip(x, self.traces)) % p

    def chunks(self):
        for i in range(0, self.q, 32768):
            yield self.split(np.arange(i, min(i + 32768, self.q), dtype=np.int64))


def corr(row, other):
    return [sum(row[(i + j) % p] * other[i] for i in range(p)) for j in range(p)]


def check_field(d, J):
    F = Field(d)
    q = F.q
    u = (3 if d == 1 else 27) if d % 2 else p
    assert logs[F.power(F.split(u), (q - 1) // (p - 1))] % 4 == 3
    assert F.power(F.split(u), (q - 1) // 2) == p - 1
    unit = F.split(F.power(F.split(u), 2))
    controls = [F.split(37), F.times(F.split(37), unit)]
    assert all(F.power(a, (q - 1) // 2) == 1 for a in controls)
    D = F.split(u)
    ctrls = controls + [F.times(c, D) for c in controls]
    freqs = np.zeros(q, dtype=np.int64)
    rows = np.zeros((4, p), dtype=np.int64)
    for x in F.chunks():
        x2 = F.times(x, x)
        freqs += np.bincount(F.pack(x2), minlength=q)
        x4 = F.times(x2, x2)
        for i, y in enumerate(ctrls):
            rows[i] += np.bincount(F.tr(F.times(y, x4)), minlength=p)
    count = twisted = 1
    factor = F.times(F.split(4), D)
    for x in F.chunks():
        x3 = F.times(F.times(x, x), x)
        rhs = [(a + b) % p for a, b in zip(x3, x)]
        count += int(freqs[F.pack(rhs)].sum())
        rhs = [(a + b) % p for a, b in zip(x3, F.times(factor, x))]
        twisted += int(freqs[F.pack(rhs)].sum())
    a = q + 1 - count
    assert a == (-1) ** d * 2 * J[0]
    b = q + 1 - twisted
    assert b == (-1) ** (d + 1) * 2 * J[1] and a * a + b * b == 4 * q
    rows = rows.tolist()
    pairs = [corr(row, row) for row in rows[:2]]
    cross = [corr(v, w) for v, w in zip(rows[:2], rows[2:])]
    h = [count_b + r for count_b, r in zip(*pairs)]
    # Equality in Z[zeta_41] iff coefficient vectors agree up to a constant.
    gauss = [0] * p
    if d % 2:
        gauss = [p ** (d // 2) * eta(r) for r in range(p)]
    else:
        gauss[0] = -(p ** (d // 2))
    assert (
        len(
            {v - 2 * ((3 * q if r == 0 else 0) - a * gauss[r]) for r, v in enumerate(h)}
        )
        == 1
    )
    # In F_q, -1 is a fourth power, so cross correlations are real.
    assert all(row[1:] == row[:0:-1] for row in cross)
    H = [count_b + r for count_b, r in zip(*cross)]
    assert (
        len({v - 2 * ((-q if r == 0 else 0) - b * gauss[r]) for r, v in enumerate(H)})
        == 1
    )
    print(
        "degree",
        d,
        "q",
        q,
        "rho",
        u,
        "gains",
        *[F.pack(c) for c in controls],
        "points",
        count,
        twisted,
        "traces",
        a,
        b,
    )
    if d == 1:
        assert all(
            r == 2 * (161 if k == 0 else 38 - 10 * eta(k)) for k, r in enumerate(h)
        )
        assert pairs[0][0] == pairs[1][0] == 161
        assert all(r == 2 * (1 if k == 0 else 42 - 8 * eta(k)) for k, r in enumerate(H))
        print(
            "pair counts s=0,1,3,9,27",
            [[a[i] for i in (0, 1, 3, 9, 27)] for a in pairs],
        )
    return a


def field_tests():
    assert eta(3) == eta(-3) == -1 and all((x**3 + x + 1) % p for x in range(p))
    J = J0 = jacobi()
    t = 2
    old = 0
    for d in range(1, 5):
        a = check_field(d, J)
        J = mul(J, J0)
        assert a == (10 if d == 1 else 10 * t - p * old)
        old, t = t, a


def triples(q, F):
    """Independent four-term expansion. Bucket the first pair, then match the second."""
    bucket = {}
    for x, a in enumerate(F):
        for y in range(x + 1):
            key = ((x + y) % q, (x**3 + y**3) % q)
            h = bucket.setdefault(key, {})
            s = (a + F[y]) % q
            h[s] = h.get(s, 0) + (1 if x == y else 2)
    out = [0] * q
    for h in bucket.values():
        for a, k in h.items():
            for b, count_b in h.items():
                out[(a - b) % q] += k * count_b
    return out


def base_checks():
    for z in range(5, 108, 2):
        if any(z % j == 0 for j in range(2, isqrt(z) + 1)):
            continue
        square = {x * x % z for x in range(1, z)}

        def sign(a, z=z, square=square):
            return 0 if a % z == 0 else 1 if a % z in square else -1

        trace = -sum(sign(r**3 + r) for r in range(z))
        v = next(r for r in range(1, z) if r not in square)
        for c in (1, v):
            data = []
            gains = [1, v**2] if z % 4 == 1 else [1]
            for a in gains:
                A = c * a
                H = [0] * z
                for x, y in product(range(z), repeat=2):
                    H[A * (x**4 - y**4) % z] += 1
                J = triples(
                    z,
                    [
                        (pow(2, -1, z) * A * x**4 + 5 * x**5 + 7 * x + 3) % z
                        for x in range(z)
                    ],
                )
                assert H[0] + 2 * z * z - 3 * z + 1 == J[0] and J[1:] == H[1:]
                data.append(H)
            result = [sum(v) for v in zip(*data)]
            if z % 4 == 1:
                assert (
                    len(
                        {
                            u - 2 * (3 * z * (s == 0) - sign(8 * c) * trace * sign(s))
                            for s, u in enumerate(result)
                        }
                    )
                    == 1
                )
            else:
                assert (
                    trace == 0
                    and len({u - z * (s == 0) for s, u in enumerate(result)}) == 1
                )
    print("prime-field and fourth-moment checks for primes 5..107 passed")


def layer(z, n, a, c):
    """Return a coefficient vector of length p, evaluated at zeta_p, scaled by p^(n+2)."""
    coeff = [0] * z
    coeff[0] = z * (z + n * (z - 1))
    for i in range(n):
        for j in range(n - i):
            M = n - a - i - j - 2 * min(i, j)
            if M <= 0:
                coeff[0] += (z - 1) ** 2
            elif M == 1 and i != j:
                coeff[0] -= z - 1
            elif M == 1:
                for x, y in product(range(1, z), repeat=2):
                    coeff[16 * c * x * y * (x * x + y * y) % z] += 1
    return coeff


def same(q, z, A, B):
    # Phi_(p^n)(X) = sum_{j=0}^{p-1} X^(j*q/p).
    assert len(A) == len(B) == q
    gap = [a - b for a, b in zip(A, B)]
    assert all(gap[i] == gap[i % (q // z)] for i in range(q))


def power_checks():
    tests = 0
    for z, n in [(5, 2), (5, 3), (5, 4), (7, 2), (7, 3), (11, 2), (13, 2)]:
        q = z**n
        for a, c in [(0, 3), (1, 2), (n - 1, 4)]:
            F = [
                (
                    3
                    + 21 * x
                    + 12 * x**5
                    + z**a * x**4 * (c + z * x * x + 2 * z * z * x**4)
                )
                % q
                for x in range(q)
            ]
            H = triples(q, F)
            A = layer(z, n, a, c)
            B = [0] * q
            for s, u in enumerate(A):
                B[s * (q // z)] = z ** (2 * n - 2) * u
            same(q, z, H, B)
            X = [z**a * x**4 * (c + z * x * x + 2 * z * z * x**4) % q for x in range(q)]
            assert sorted(X) == sorted(z**a * c * x**4 % q for x in range(q))
            tests += 1
    print("cyclic prime powers, exact controls and paired phases", tests)


def paired():
    # The first four digit rows, transcribed separately from the paper.
    t = [[32, 3], [3, 0, 36], [14, 31, 26, 3], [27, 16, 29, 19, 7]]
    s = [[22, 3], [39, 5, 13], [29, 40, 16, 22], [36, 20, 0, 40, 27]]

    def coeff(T, j):
        return sum(row[j] * p**k for k, row in enumerate(T) if len(row) > j)

    def phi(u):
        return [(coeff(s, j) + u * coeff(t, j)) % p**4 for j in range(5)]

    w = -(coeff(s, 2) // p) * pow(coeff(t, 2) // p, -1, p**3) % p**3
    assert w == 18797
    for u in [19, w]:
        c = phi(u)
        centers = [
            x
            for x in range(p**2)
            if (c[2] + 3 * c[3] * x + 6 * c[4] * x * x) % p**4 == 0
        ]
        assert len(centers) == 1
        z = centers[0]
        assert z % p == 13 if u == 19 else z == 0

        def F(x, c=c):
            v = 0
            for a in c[::-1]:
                v = (v * x + a) % p**4
            return v

        assert all(
            (F(z + y) + F(z - y) - 2 * F(z) - 2 * p**3 * 37 * y**4) % p**4 == 0
            for y in range(p**2)
        )
        print("u", u, "center mod 1681", z, "quartic", (c[4] // p**3) % p)
    for u in range(p):
        assert (phi(u)[2] % p**2 == 0) == (u == 19)
    for v in range(p):
        c = phi(19 + p * v)
        assert c[4] == p**3 * 37
        assert (
            (c[2] // p**2 + 3 * (c[3] // p**2) * (-(35 + 36 * v) * pow(114, -1, p))) % p
        ) == 0
    row = [a + b for a, b in zip(layer(p, 4, 3, 37), layer(p, 4, 3, 5))]
    assert (
        len(
            {
                x - 2 * ((22683 if i == 0 else 0) - 10 * eta(i))
                for i, x in enumerate(row)
            }
        )
        == 1
    )
    print("p^6 times mean collision at level 4 = 22683 - 10 sqrt(41)")


def all_twists():
    for d, a in [(1, 10), (3, 8), (9, -10), (27, -8)]:
        N = sum((r**4 - d) % p == 0 for r in range(p))
        assert -sum(eta(r**3 + 4 * d * r) for r in range(p)) == a
        H = [0] * p
        for A, x, y in product((37, 5), range(p), range(p)):
            H[A * (x**4 - d * y**4) % p] += 1
        assert (
            len(
                {
                    v - 2 * ((p * (N - 1) if r == 0 else 0) - a * eta(r))
                    for r, v in enumerate(H)
                }
            )
            == 1
        )
        print("twist", d, "N", N, "trace", a)


def monomials():
    for z, max_n in [(5, 8), (7, 6), (41, 3)]:
        for n in range(1, max_n + 1):
            q = z**n
            A = [0] * q
            B = [0] * q
            for i in range(q):
                A[(3 * i**4 + z * i**6) % q] += 1
            if n % 4 == 1:
                for i in range(z):
                    B[3 * i**4 * (q // z) % q] += z ** (n - 1 - n // 4)
            else:
                B[0] = z ** (n - (n + 3) // 4)
            same(q, z, A, B)
    print("exact zero-frequency amplitudes at 17 levels verified")


if __name__ == "__main__":
    paired()
    all_twists()
    monomials()
    base_checks()
    power_checks()
    field_tests()
