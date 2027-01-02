"""All comparisons in the certificates are exact. Run with Python 3.10+.

Original ideas and questions by Yuta Shibahara (corcondor).
Joint research by Yuta Shibahara and AI. Unrefereed.
"""

from fractions import Fraction as Q
from math import comb, lcm, prod
from itertools import permutations, combinations

import spectrum as sp

if not __debug__:
    raise RuntimeError("This checker requires assertions.")


def finite(m, cap=12):
    """Compute power sums at the integer scale den * C_m/m."""
    den = 2 * m * lcm(*range(1, m + 1)) ** 2
    top, mid = sp.data(cap)
    P = [[1] + [0] * cap]
    for j in range(1, m):
        new = P[-1].copy()
        factor = 1
        for d in range(1, min(cap, j) + 1):
            i = j - d + 1
            q, r = divmod(den * (m - i), 2 * m * i * i * (i + 1))
            assert r == 0
            factor *= -q
            w = factor * (top if i == 1 else mid)[d]
            prev = P[max(0, i - 2)]
            for k in range(d, min(j, cap) + 1):
                new[k] += w * prev[k - d]
        P.append(new)
    c = P[-1]
    t = [0]
    for j in range(1, cap + 1):
        t.append(-sum(c[i] * t[j - i] for i in range(1, j)) - j * c[j])
    return t, den


def det(A):
    # Fraction-free elimination, including row swaps.
    v = [row.copy() for row in A]
    sign = 1
    div = 1
    for k in range(len(v) - 1):
        if v[k][k] == 0:
            i = next((i for i in range(k + 1, len(v)) if v[i][k]), None)
            if i is None:
                return 0
            sign = -sign
            v[k], v[i] = v[i], v[k]
        p = v[k][k]
        for i in range(k + 1, len(v)):
            for j in range(k + 1, len(v)):
                v[i][j], r = divmod(p * v[i][j] - v[i][k] * v[k][j], div)
                assert not r
        div = p
    return sign * v[-1][-1]


def H(t, r, k):
    return det([t[i + k : i + k + r] for i in range(r)])


def transform(p):
    k = len(p) - 1
    return [Q(v, 29**k * comb(k, i)) for i, v in enumerate(sp.transform(p, 29, k))]


def test_moments():
    prefix = sp.run(28)[-1]
    M = [[]]
    for j in range(1, 12):
        t = [-Q(j * x, sp.den(28)) for x in prefix[j]]
        for i in range(1, j):
            col = sp.conv(prefix[i], M[j - i])
            t = [a - b / sp.den(28) for a, b in zip(t, col)]
        M.append(t)
    bound = [Q(0)] + [max(map(abs, transform(p))) for p in M[1:]]
    err = [Q(0)] + [sp.tail(28, j) for j in range(1, len(M))]
    print("k, prefix minimum control and error bound for the 2 by 2 minor (truncated)")
    for k in range(1, 10):
        poly = [
            a - b for a, b in zip(sp.conv(M[k], M[k + 2]), sp.conv(M[k + 1], M[k + 1]))
        ]
        h = min(transform(poly))
        e = sum(
            err[j] * (bound[2 * k + 2 - j] + err[2 * k + 2 - j])
            for j in (k, k + 1, k + 1, k + 2)
        )
        assert h > e
        print(k, sp.dec(h, 9), sp.dec(e, 13))
    for m in range(3, 30):
        a = sp.powers(m - 1, m, 11)
        assert all(a[k] * a[k + 2] > a[k + 1] ** 2 for k in range(1, 10))
    k = 10
    R = 26 + Q(41, 1000) * (k + 2)
    score = R * (Q(23, 14) ** 2 * Q(3, 5) ** k + Q(9, 14) ** 2 * Q(3, 20) ** k)
    score += Q(2, 25) * R**2 * Q(15, 14) ** 2 * Q(9, 100) ** k
    assert score < Q(433, 1000)
    print(
        "Orders 3..29, shifts 1..9 OK. Relative bound at 10 (truncated)",
        sp.dec(score, 9),
    )
    return M, err


def minor(M, rows, cols, k):
    d = len(rows)
    a = [Q(0)] * (d * k + sum(rows) + sum(cols) + 1)
    for p in permutations(cols):
        sig = sum(x > y for i, x in enumerate(p) for y in p[i + 1 :])
        v = [Q((-1) ** sig)]
        for i, j in zip(rows, p):
            v = sp.conv(v, M[k + i + j])
        a = [u + w for u, w in zip(a, v)]
    return a


def det_error(M, err, k, r):
    # Expand by selecting rows and columns that use a tail entry.

    E = Q(0)
    A = tuple(range(r))
    for size in range(1, r + 1):
        for B in combinations(A, size):
            for C in combinations(A, size):
                rows = tuple(i for i in A if i not in B)
                cols = tuple(i for i in A if i not in C)
                w = sum(
                    prod(err[i + j + k] for i, j in zip(B, p)) for p in permutations(C)
                )
                E += max(map(abs, transform(minor(M, rows, cols, k)))) * w
    return E


def control(v, low, high):
    # Bernstein form on [1/high,1/low]. high=None gives the endpoint 0.
    n = len(v) - 1
    a = Q(1, high) if high else Q(0)
    b = Q(1, low)
    q = [Q(0)] * (n + 1)
    for i, x in enumerate(v):
        for j in range(i + 1):
            q[j] += x * comb(i, j) * a ** (i - j) * (b - a) ** j
    return [
        sum(q[i] * Q(comb(t, i), comb(n, i)) for i in range(t + 1))
        for t in range(n + 1)
    ]


def zero_shift(M, err):
    # Take the first row times u.
    # u H30 = (1-u)H22 - u* (s1^2*s4 -2*s1*s2*s3+s2^3).
    z = [[1], *M[1:]]
    upper = [Q(1)] + [
        max(map(abs, transform(p))) + rho for p, rho in zip(M[1:], err[1:])
    ]
    for r in [2, 3]:
        a = tuple(range(r))
        g = minor(z, a, a, 0)
        h = minor(z, a[1:], a[1:], 0)
        p = [0] + g
        for i, x in enumerate(h):
            p[i] += x
            p[i + 1] -= 2 * x
        # since uH with 1 at (0,0) + (1-2u) times the cofactor
        e = Q(0)
        for t in permutations(a):
            for i in a:
                e += err[i + t[i]] * prod(upper[j + t[j]] for j in a if i != j)
        h = min(transform(p))
        print("H0", r, sp.dec(h, 9), sp.dec(e, 9))
        assert h > e


def witness(M, err):
    f = [[17], [-62, 10], [35]]
    sq = [[0] * (5 - i) for i in range(5)]
    for i, a in enumerate(f):
        for j, b in enumerate(f):
            for d, v in enumerate(sp.conv(a, b)):
                sq[i + j][d] += v
    for k, lo in [(2, 138), (3, 48)]:
        p = [Q(0)] * (k + 5)
        for i, a in enumerate(sq):
            for j, v in enumerate(sp.conv(a, M[k + i])):
                p[j] += v
        e = sum(
            err[k + i] * max(map(abs, control(a, lo, None))) for i, a in enumerate(sq)
        )
        h = max(control(p, lo, None))
        print("Square witness", k, lo, sp.dec(h, 12), sp.dec(e, 12))
        assert h + e < -Q(1, 1000)
        assert max(control(M[k], lo, None)) + err[k] < 3
    assert 3000 * 114**2 < 40_000_000


# (shift, size) -> [(first order, sign), ...] for m >= 5.
# Only leading signs needed for each application are tabulated.
cuts = {
    (0, 2): [(5, 1)],
    (0, 3): [(5, 1)],
    (0, 4): [(5, -1)],
    (1, 3): [(5, 1)],
    (2, 3): [(5, 1), (138, -1)],
    (3, 3): [(5, 1), (48, -1)],
    (4, 3): [(5, 1)],
    (5, 3): [(5, 1)],
    (1, 4): [(5, -1)],
    (2, 4): [(5, -1), (11, 1), (133, -1)],
    (3, 4): [(5, -1), (8, 1), (35, -1)],
    (4, 4): [(5, -1), (8, 1), (20, -1)],
    (5, 4): [(5, -1), (7, 1), (15, -1)],
}


def sign_at(k, r, m):
    return [s for a, s in cuts[k, r] if a <= m][-1]


def support(M, err):
    cap = Q(5, 3)
    # For m>=29, certify cap*G(2,3)-G(2,4)>0 via two polynomials
    coef = []
    rad = []
    for k in (3, 4, 5):
        coef.append([cap * x - y for x, y in zip(M[k] + [0], M[k + 1])])
        rad.append(cap * err[k] + err[k + 1])
    lo = min(transform(coef[0])) - rad[0]
    P = [x - y for x, y in zip(sp.conv(coef[0], coef[2]), sp.conv(coef[1], coef[1]))]
    z = [max(map(abs, transform(t))) + r for t, r in zip(coef, rad)]
    minor_lo = min(transform(P)) - z[0] * rad[2] - z[2] * rad[0] - 2 * z[1] * rad[1]
    print(
        "Cap 5/3, lower bounds (truncated) from order 29",
        sp.dec(lo, 8),
        sp.dec(minor_lo, 8),
    )
    assert min(lo, minor_lo) > 0

    def threshold(a, b, c, d):
        assert a > 0 and a * c > b * b
        return (c**3 - 2 * b * c * d + a * d * d) / (a * c - b * b)

    for m in range(4, 48):
        t, v = finite(m, 8)
        s = [Q(z, v**i) for i, z in enumerate(t)][3:]
        va = [cap * x - y for x, y in zip(s, s[1:])]
        low = threshold(*s[1:5])
        high = cap * s[4] - threshold(*va[:4])
        assert high > low and s[5] > low and (high > s[5] if m < 44 else high < s[5])
    print("Energy cap 5/3, strict degree 4 completions through order 47")


def large(M, err):
    # The unshifted 4 by 4 case uses the earlier cubic in spectrum.py.
    print("size, shift, inclusive interval, sign, scaled minimum and error")
    for (k, r), bands in cuts.items():
        if k == 0:
            continue
        a = tuple(range(r))
        e = det_error(M, err, k, r)
        v = minor(M, a, a, k)
        lo = 29
        for hi in [x - 1 for x, s in bands if x > 29] + [None]:
            sigma = sign_at(k, r, lo)
            margin = min(sigma * x for x in control(v, lo, hi))
            assert margin > e
            power = 0
            while margin * 10**power < 1:
                power += 1
            print(
                r,
                k,
                lo,
                hi or "inf",
                sigma,
                "x10^" + str(power),
                sp.dec(margin * 10**power, 7),
                sp.dec(e * 10**power, 10),
            )
            if hi is not None:
                lo = hi + 1
    support(M, err)
    zero_shift(M, err)
    witness(M, err)


def maxima(m, k):
    # A negative leading minor, with the earlier ones positive.
    def stop(j):
        if j >= 1 and sign_at(j, 3, m) < 0:
            return 3
        return 4 if sign_at(j, 4, m) < 0 else 5

    real = 2 * stop(k) - 3
    return real, min(real, 2 * stop(k + 1) - 2)


def compressed(t, k, r):
    # Project multiplication, using exact elimination. No eigensolver.
    aug = [[Q(t[k + i + j]) for j in range(r)] + [Q(t[k + i + r])] for i in range(r)]
    for i in range(r):
        p = aug[i][i]
        assert p > 0
        aug[i] = [x / p for x in aug[i]]
        for j in range(r):
            if j != i:
                aug[j] = [x - aug[j][i] * y for x, y in zip(aug[j], aug[i])]
    last = [row[-1] for row in aug]
    v = [1] + [0] * (r - 1)
    for j in range(2 * r):
        assert sum(x * t[k + i] for i, x in enumerate(v)) == t[k + j]
        v = [x + v[-1] * y for x, y in zip([0] + v[:-1], last)]
    return last


def traces_from_coeff(p, k):
    a = [0]
    for j in range(1, k + 1):
        a.append(
            -Q(
                sum(p[i] * a[j - i] for i in range(1, min(j, len(p))))
                + (j * p[j] if j < len(p) else 0),
                p[0],
            )
        )
    return a


def transition(t, v, k, positive):
    # h in [0,1]. Mix normalized traces at lengths k and k+1.
    # Endpoints give opposite strict signs. The proof gives uniqueness.
    m0 = [v * x for x in t]
    m1 = t[1:] + [0]
    grid = 10**10

    def value(h):
        a = [(grid - h) * x + h * y for x, y in zip(m0, m1)]
        return H(a, 3, k) * (1 if positive else -1)

    lo, hi = 0, grid
    assert value(lo) > 0 > value(hi)
    while lo + 1 < hi:
        j = (lo + hi) // 2
        if value(j) > 0:
            lo = j
        else:
            hi = j
    return lo


def windows():
    print(
        "Mixed shifts, m, lower grid indices for tau and s*, in h=s/(1+s) with step 1e-10"
    )
    for m in (48, 49, 62, 80, 96, 119, 130, 131, 132, 133, 134, 135, 136, 137):
        t, v = finite(m, 8)
        left = transition(t, v, 3, False)
        right = transition(t, v, 2, True)
        assert abs(left - right) > 1 and (left < right) == (m < 133)
        print(m, left, right)


def ceiling(m, t, v):
    # Minimal possible upper spectral edge for degree five at shift 3.
    scale = 10**10

    def upper(h):
        f = [h * x * v - scale * y for x, y in zip(t, t[1:])]
        return all(H(f, r, 3) > 0 for r in (1, 2, 3))

    lo, hi = 0, 64 * scale
    assert not upper(lo) and upper(hi)
    while lo + 1 < hi:
        j = (lo + hi) // 2
        if upper(j):
            hi = j
        else:
            lo = j
    return lo


def peak_weight(t, v, lo):
    a, b, c, d, e = [Q(t[3 + i], v ** (3 + i)) for i in range(5)]
    p = (b * c - a * d) / (a * c - b * b)
    q = (b * d - c * c) / (a * c - b * b)
    resid = (e + p * d + q * c) / a
    mu = b / a
    var = c / a - mu * mu

    def weight(x):
        assert x > mu and x * x + p * x + q > 0 and 2 * x + p > 0
        return 1 / (1 + (x - mu) ** 2 / var + (x * x + p * x + q) ** 2 / resid)

    return (weight(Q(lo + 1, 10**10)), weight(Q(lo, 10**10)))


def peaks():
    print("Minimum upper edge at shift 3 and degree 5. Grid indices in units 1e-10")
    last = 0
    for m in range(4, 48):
        t, v = finite(m, 8)
        lo = ceiling(m, t, v)
        assert lo > last + 1
        last = lo
        if m <= 43:
            assert 3 * (lo + 1) < 5 * 10**10
            if m in (4, 42, 43):
                print(m, lo)
        else:
            assert 3 * lo > 5 * 10**10
            a, b = peak_weight(t, v, lo)
            assert b - a < a / 10**7
            print(
                m,
                lo,
                "weight strictly between",
                sp.dec(a, 20),
                sp.dec(b + Q(1, 10**20), 20),
            )


def small():
    L = sp.direct(48)[0]
    last_row = []
    count = 0
    print("first m in band, maximal degrees real/nonnegative at shifts 0..4")
    for m in range(3, 139):
        t, v = finite(m, 12)
        t[0] = m - 1
        if m <= 48:
            d = traces_from_coeff(L[m], 12)
            assert all(t[j] * m**j == d[j] * v**j for j in range(1, 13))
        if m < 5:
            for k in range(6):
                assert all(H(t, r, k) > 0 for r in range(1, m)) and H(t, m, k) == 0
            continue
        for k, r in cuts:
            assert sign_at(k, r, m) * H(t, r, k) > 0
        for k in range(2, 5):
            if sign_at(k, 4, m) > 0:
                assert H(t, 5, k) < 0
                count += 1
        row = [maxima(m, k) for k in range(5)]
        if last_row != row:
            print(m, *[f"{a}/{b}" for a, b in row])
        last_row = row
        for k, (r, _) in enumerate(row):
            compressed(t, k, (r + 1) // 2)
        if m in (47, 48, 137, 138):
            k = 2 if m > 48 else 3
            h = Q(H(t, 3, k), v ** (3 * k + 6))
            pivot = Q(H(t, 3, k), H(t, 2, k) * t[k] * v**4)
            print(
                "boundary m, shift, H3, normalized square residual",
                m,
                k,
                sp.dec(h, 16),
                sp.dec(pivot, 16),
            )
        if m == 47:
            c = compressed(t, 3, 3)
            print(
                "47, coefficients for the projection of X^3",
                *[sp.dec(x / v ** (3 - i), 13) for i, x in enumerate(c)],
            )
    assert count == 122 + 27 + 12
    print("Negative order-five determinants", count)
    print("ODE and integer walk sums agree through degree 12, orders 3..48")
    print("Exact compression tests passed at all five shifts for orders 5..138")


if __name__ == "__main__":
    large(*test_moments())
    small()
    windows()
    peaks()
