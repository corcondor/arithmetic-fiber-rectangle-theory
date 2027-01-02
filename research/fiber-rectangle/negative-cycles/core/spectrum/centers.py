"""Read the local quadratic coefficient of a centered quartic.
Research questions by Yuta Shibahara (corcondor).
Joint research by Yuta Shibahara and AI. Standard library, Python 3.10+.
"""

from fractions import Fraction as F
from itertools import product
from math import comb, factorial, isqrt
from functools import cache

if not __debug__:
    raise RuntimeError("Keep assertions enabled")
p = 41
A = 114
B = 37
SQ = {x * x % p for x in range(p)}
ETA = [0 if not x else (1 if x in SQ else -1) for x in range(p)]
T22 = [
    71479509051,
    139005989962,
    5540535451,
    24500662412,
    96926910508,
    51702949017,
    175869713118,
    23750521205,
]
T38 = [
    70140745307,
    156647506903,
    28254811668,
    54336526330,
    193493019581,
    66444944154,
    115276919995,
    166253648435,
]


def interval_atan(a):
    t = sum(F((-1) ** j, (2 * j + 1) * a ** (2 * j + 1)) for j in range(16))
    return t, t + F(1, 33 * a**33)


@cache
def cosbounds(h):
    # Machin's identity and Lagrange remainder on [0,pi].
    h = min(h % p, (-h) % p)
    x, y = interval_atan(5)
    u, v = interval_atan(239)
    low = 2 * h * (16 * x - 4 * v) / p
    high = 2 * h * (16 * y - 4 * u) / p
    t = F((10**20 * low.numerator) // low.denominator, 10**20)
    assert 0 <= t <= high < 4
    poly = sum((-1) ** j * t ** (2 * j) / factorial(2 * j) for j in range(21))
    err = high - t + 4**41 * F(1, factorial(41))
    return poly - err, poly + err


def interval(a):
    return tuple(sum(k * cosbounds(j)[i] for j, k in enumerate(a)) for i in range(2))


def sqrt_interval(a):
    q = 10**18
    z = isqrt((q * q * a.numerator) // a.denominator)
    return F(z, q), F(z + 1, q)


def dec(a, b, j=10):
    scale = 10**j
    m = (a.numerator * scale) // a.denominator
    assert m == (b.numerator * scale) // b.denominator
    return str(m // scale) + "." + str(m % scale).zfill(j)


def table(d, b=B, r=p):
    row = [0] * r
    f = [2 * (A * d * x * x + b * x**4) % r for x in range(r)]
    for u, v in product(f, repeat=2):
        row[(u - v) % r] += 1
    return tuple(row)


def separate():
    for r in (13, 17, 29, 37, 41, 73, 89, 97):
        m = (r - 1) // 4
        k = 2 * m + 2
        # Here we take the coefficient of x^2 to be 2*A*d.
        c = (
            (-1) ** (m + 1)
            * comb(2 * m + 2, m + 1)
            * (m + 1) ** 2
            * m
            * (2 * m + 1)
            * pow(12, -1, r)
            % r
        )
        assert c != 0
        for d in range(r):
            h = table(d, 1, r)
            assert (
                sum(n * s**k for s, n in enumerate(h)) % r
                == c * (2 * A * d) ** 4 * 2 ** (2 * m - 2) % r
            )
    classes = []
    for b in [37, 5, 29, 15]:
        positions = {}
        for d in range(p):
            h = table(d, b)
            positions.setdefault(pow(d, 4, p), h)
            assert h == positions[pow(d, 4, p)]
            if b == B:
                assert h[0] == (161 if not d else 117 if d in SQ else 121)
        assert len(positions) == len(set(positions.values())) == 11
        values = sorted((*interval(v), d) for d, v in positions.items())
        widths = []
        roots = []
        for (a, end_a, _), (b0, r0, _) in zip(values, values[1:]):
            widths.append((b0 - end_a, r0 - a))
            roots.append(
                (
                    sqrt_interval(b0)[0] - sqrt_interval(end_a)[1],
                    sqrt_interval(r0)[1] - sqrt_interval(a)[0],
                )
            )
        gap = min(x for x, _ in widths), min(y for _, y in widths)
        rootgap = min(x for x, _ in roots), min(y for _, y in roots)
        print("quartic", b, "min gap", dec(*gap), "amplitude gap", dec(*rootgap))
        classes.append((gap, rootgap))
        if b == B:
            assert gap[0] > 2
            for end_a, h, d in values:
                print(
                    "d^4",
                    d,
                    "intensity",
                    dec(end_a, h),
                    "P",
                    dec(end_a / (p * p), h / (p * p)),
                )
    for gap, rootgap in classes[1:]:
        assert gap[1] < classes[0][0][0] and rootgap[1] < classes[0][1][0]


def value(coef, x, q):
    out = 0
    for a in reversed(coef):
        out = (out * x + a) % q
    return out


def check_branches():
    look = {table(d): pow(d, 4, p) for d in range(p)}
    assert len(look) == 11
    trials = 0
    for w in range(p):
        u = 19 + p * w
        phi = [x + u * y for x, y in zip(T38, T22)]
        half = [comb(i, 2) * a for i, a in enumerate(phi) if i >= 2]
        c = 0
        digits = []
        for s in range(5):
            scale_index = s // 2
            n = 3 + s + 2 * scale_index
            q = p**n
            valid = [
                v for v in range(p) if value(half, c + v * p**s, p ** (s + 3)) == 0
            ]
            assert len(valid) == 1
            t = valid[0]
            digits.append(t)
            labels = []
            for v in range(p):
                center = c + v * p**s
                F0 = value(phi, center, q)
                level = []
                for x in range(p):
                    y = p**scale_index * x
                    z = (
                        value(phi, center + y, q) + value(phi, center - y, q) - 2 * F0
                    ) % q
                    if s % 2 == 0:
                        z = (z + 2 * p**2 * B * y**4) % q
                    assert z % (q // p) == 0
                    level.append(z // (q // p))
                assert level == [
                    2 * (A * (v - t) * x * x + B * x**4) % p for x in range(p)
                ]
                h = [0] * p
                for x in level:
                    for y in level:
                        h[(x - y) % p] += 1
                labels.append(look[tuple(h)])
                # Remove the calibrated quartic, then add two quadratic phases.
                chirp = [(z - 2 * B * x**4) % p for x, z in enumerate(level)]
                measured = [
                    (
                        chirp[(k + 1) * pow(2, -1, p) % p]
                        + chirp[(k - 1) * pow(18, -1, p) % p]
                    )
                    % p
                    for k in range(p)
                ]
                assert measured == [2 * A * (v - t) * k % p for k in range(p)]
                trials += 1
            for v in range(p):
                cand = [x for x in range(p) if pow(v - x, 4, p) == labels[v]]
                assert t in cand
                if len(cand) > 1:
                    assert len(cand) == 4
                    h = (cand[0] - v) % p
                    v2 = (v + 2 * h) % p
                    assert [x for x in cand if pow(v2 - x, 4, p) == labels[v2]] == [t]
            c += p**s * t
        if w in (0, 7, 40):
            print("weight", u, "successive digits", *digits, "center", c, "mod", p**5)
    print("translated paired phases, adaptive tests and coherent readouts", trials)


def copies():
    counts = [1] + [0] * (p - 1)
    for k in range(1, 8):
        counts = [sum(counts[(t - x * x) % p] for x in range(p)) for t in range(p)]
        if k % 2:
            assert counts == [p ** (k - 1) + e * p ** ((k - 1) // 2) for e in ETA]
        else:
            assert counts == [
                p ** (k - 1) + (p * (t == 0) - 1) * p ** (k // 2 - 1) for t in range(p)
            ]
        lower, upper = [
            sum(sqrt_interval(F(z))[i] for z in counts) ** 2 / p ** (k + 1)
            for i in range(2)
        ]
        print("copies", k, "optimal success", dec(lower, upper, 12))
        assert 0 < lower < upper < 1


if __name__ == "__main__":
    separate()
    check_branches()
    copies()
