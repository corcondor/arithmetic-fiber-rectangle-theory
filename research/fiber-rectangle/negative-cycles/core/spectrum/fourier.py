"""All comparisons in the certificates are exact. Run with Python 3.10+.

Original ideas and questions by Yuta Shibahara (corcondor).
Joint research by Yuta Shibahara and AI. Unrefereed.
"""

from fractions import Fraction as Q
from math import factorial, comb

import spectrum as sp

if not __debug__:
    raise RuntimeError("This checker requires assertions.")


def d(k):
    return 2**k * factorial(k) ** 2


def positive_on_ray(p, t=0):
    for i in range(len(p)):
        assert (
            sum(a * comb(j, i) * t ** (j - i) for j, a in enumerate(p) if j >= i) >= 0
        )


def shift(k, j):
    # First admissible gap, followed by the decreasing integral at that gap.
    return Q((k - j + 1) ** 2 * (k - j + 2), (k + 1) ** 2 * (k + 2)) * (
        1 + Q(k + 2, 3 * j - 1)
    )


def bounds():
    k0 = 80
    w = sp.jet(k0 + 1)[0]
    u = [Q(abs(w[i + 1]), d(i)) for i in range(k0 + 1)]
    top, mid = sp.data(120)
    lo, hi = Q(572, 1000), Q(578, 1000)
    assert lo**2 * k0 < u[k0] ** 2 < hi**2 * k0 * (1 - Q(29, 40 * k0)) ** 2
    assert u[k0] / u[k0 - 1] < 2
    assert all(u[k] <= Q(k + 1, 4) for k in range(1, k0 + 1))
    v = [Q(1)]
    for k in range(1, 121):
        if k <= k0:
            assert u[k] ** 2 <= k * u[k0] ** 2 / k0
        start = Q(top[k], d(k))
        v.append(
            start
            + sum(
                v[k - j] * Q(mid[j], d(j) * comb(k, j) ** 2) * shift(k, j)
                for j in range(1, k + 1)
            )
        )
        if k <= k0:
            assert (start / (k + 1)) ** 2 >= 4 * hi**2 * k**3
        if k <= k0:
            assert (v[k] / (k + 1)) ** 2 <= 4 * lo**2 * (k + Q(4, 3)) ** 3
        assert start / (k + 1) >= 1 + Q(3 * k, 2)
        assert (v[k] / (k + 1)) ** 2 <= (1 + Q(14 * k, 15)) ** 2 * (1 + Q(25 * k, 16))
    a, b0 = Q(14, 15), Q(25, 16)
    positive_on_ray(
        [
            x - 4 * hi**2 * comb(3, i) * Q(5, 3) ** (3 - i)
            for i, x in enumerate(sp.conv([1, b0], [1, 2 * a, a * a]))
        ],
        120,
    )
    assert (2 * Q(1698, 1000) - Q(5, 4)) ** 2 > 4 * a + a * a
    b = 80
    assert Q(3, 2 * b) + Q(5, 2 * b * b) + Q(
        108 * (b + 1) ** 2, b**2 * (b - 1) ** 2
    ) + Q(81 * (b + 1) ** 2, (b - 1) ** 2 * (b - 2) ** 2) < Q(1, 10)
    assert 2 * b * b + 9 * b <= Q(9 * b * b, 4)
    # (1+1/(2k)+1/(2k^2))^2 (1-1/k) >= 1 for k>=81
    positive_on_ray([-1, -1, -3, 1], 81)
    print("Run bounds through 80 and velocity induction OK")


def fourier():
    # log((1+3t^2/2)/(1.16 t^3)) integrated from 0 to 3/2.
    # atan(z) >= pi/2 - u + u^3/3 - u^5/5, u=1/z=sqrt(8/27).
    # In the final term, 2/sqrt(3/2)*u = 8/9.
    Y = Q(3, 2)
    V = (1 + Q(3, 2) * Y**2) / (Q(116, 100) * Y**3)
    pi_lo, pi_hi = Q(314, 100), Q(22, 7)
    assert V > 1 and Q(816, 1000) ** 2 < Q(2, 3)
    a = (
        Y * (1 + (V - 1) / V)
        + Q(816, 1000) * pi_lo
        - Q(8, 9) * (1 - Q(8, 81) + Q(8, 27) ** 2 / 5)
    )
    assert 2 * a / pi_hi > Q(17, 8)
    assert (Q(41, 20) * Q(3, 2) + Q(17, 8)) ** 2 > 27
    for x in (Q(9, 100), Q(1, 10)):
        assert x / 2 - Q(41, 20) * x * x - 4 * x**3 - Q(1, 200) > Q(1, 50)
    print("Fourier constants and both endpoints OK", sp.dec(2 * a / pi_hi))


def signs(R, N, q, d0):
    # Integer power series after dividing by the site factors
    a = R.numerator
    b = R.denominator
    top, mid = sp.data(N)
    Y = []
    D = [sp.den(j) * b**j for j in range(N + 1)]
    x = [(-a) ** length * mid[length] for length in range(N + 1)]
    A = [1]
    # store P_j / prod(1-st) multiplied by D_j
    limit = d0
    y = [1] + [0] * limit
    prod = [1]
    lo = [Q(1)]
    hi = [Q(1)]
    for j in range(1, N + 1):
        d = min(j, d0)

        a0 = D[j] // D[j - 1]
        for i in range(1, len(y)):
            y[i] += j * y[i - 1]
        y = [u * a0 for u in y]
        # always precompute up to d coefficients for every s
        Y.append(y)
        v = [top[j] * (-a) ** j] + [0] * limit
        am = abs(v[0])
        for s in range(1, j + 1):
            c = x[j - s]
            row = Y[s - 1]
            for i in range(limit + 1):
                v[i] += c * row[i]
            am += abs(c) * A[s - 1] * (D[s] // D[s - 1])
        y = v
        prod = sp.conv(prod, [1, -j])[: d + 1]
        A.append(am)
        vv = [0] * (d + 1)
        for i, term in enumerate(prod):
            for j0 in range(d + 1 - i):
                vv[j0 + i] += y[j0] * term
        eps = sum(abs(vv[k]) * q ** (d - k) for k in range(1, d + 1))
        c = Q(vv[0], D[j])
        g = Q(eps, D[j] * q**d)
        if d < j:
            assert 2 * j * j <= q * (d + 2)
            g += Q(2 * am * comb(j, d + 1) * j ** (d + 1), D[j] * q ** (d + 1))
        lo.append(c - g)
        hi.append(c + g)

    return lo, hi, Q(A[-1], D[-1])


def cut(R, N, q, d0, orient):
    """Bound every term crossing the cut, retaining the signed left prefix."""
    a, b = R.numerator, R.denominator
    lo, hi, A = signs(R, N, q, d0)
    h = N + int(R) + 25
    top, mid = sp.data(h)
    J = [sp.den(s) for s in range(N + h + 2)]
    assert q > N
    mult = q ** (d0 + 1)
    # Additional factor D_s in each coefficient included before summing.
    B = [0]
    for length in range(1, N + 1):
        s = N - length
        idx = max(0, s - 1)
        f = max(abs(lo[idx]), abs(hi[idx])) * a**length * b**s * J[s] * mult
        assert f.denominator == 1
        B.append(f.numerator)
    d = h + 1
    assert Q((d + 2) ** 5 * R, (d + 1) ** 6) < Q(1, 2)
    Y = Q(1080 * (d + 1) ** 5 * R**d, factorial(d))
    U, V = Y, A * Y
    for j in range(1, h + 1):
        U += Q(mid[j] * a**j * J[N] * (N + j + 2), b**j * J[N + j])
        num = 0
        for length in range(1, min(N, h - j) + 1):
            X = top if length == N else mid
            num += abs(X[length + j] - X[length] * mid[j]) * B[length]
        V += Q(num * a**j, b ** (N + j) * J[N + j] * mult)
    bound = lo[N] if orient == 1 else -hi[N]
    assert U < Q(1, 20)
    assert U < Q(6, 1000) and V < bound * Q(5, 10**8)
    print(
        "R",
        str(R),
        "N",
        N,
        "H",
        h,
        "terms",
        d0 + 1,
        "sign",
        orient,
        "U",
        sp.dec(U, 7),
        "lower",
        sp.dec(bound, 10),
        "V/lower",
        sp.dec(V / bound, 12),
    )
    assert bound > 0 and V < bound * (1 - 2 * U)


radii = [
    (Q(7, 10), 21),
    (Q(29, 10), 32),
    (Q(36, 5), 45),
    (15, 68),
    (26, 104),
    (42, 156),
    (64, 228),
]


def exterior():
    for i, (R, N) in enumerate(radii):
        cut(R, N, 4900, (9 * R.numerator) // (5 * R.denominator) + 18, (-1) ** (i + 1))


def constants():
    from math import isqrt

    rs = [Q(r) for r, _ in radii]
    assert sum(1 / r for r in rs) > Q(2056, 1000)
    assert sum(isqrt((10**12 * r.denominator) // r.numerator) for r in rs) > 2888000
    assert Q(7, 4) + Q(3, 2) * (
        sum(Q(1, j * j * (j + 1)) for j in range(1, 101)) + Q(1, 20000)
    ) < Q(2718, 1000)
    assert Q(190, 1000) * 70 - Q(25, 2) - Q(3, 70) > 0
    assert (Q(338, 1000) - Q(1, 3)) * 4900 > Q(13944, 1000)
    print("Seven real roots, trace constants and angular bounds OK")


def crosscheck():
    # Independent triangular, run-prefix and denominator-cleared evaluations.
    panel = sp.run(20)
    L = sp.direct(21)[0]
    for m in range(2, 22):
        c = panel[m - 1]
        den = sp.den(m - 1)
        for k, row in enumerate(c):
            a = sum(x * m ** (k - j) for j, x in enumerate(row))
            assert a * L[m][0] == L[m][k] * den
    for R in (Q(7, 10), Q(36, 5), 15):
        lo, hi, A = signs(R, 20, 4900, 20)
        for n in range(1, 21):
            c = panel[n]
            poly = [
                sum(t[i] * R**k for k, t in enumerate(c) if k >= i) / Q(sp.den(n))
                for i in range(n + 1)
            ]
            radius = sum(abs(poly[i]) / 4900**i for i in range(1, n + 1))
            assert lo[n] == poly[0] - radius and hi[n] == poly[0] + radius
        assert A == sum(t[0] * (-R) ** k for k, t in enumerate(panel[-1])) / Q(
            sp.den(20)
        )
    print("Triangular polynomials, site recurrence and cut evaluation OK")


def prefix(limit, D, precision=192):
    """Truncated triangular evaluation with a fixed denominator 2^precision."""
    _, B, K = sp.jet(D + 1)
    bs = [abs(B[i + 1]) << precision for i in range(D + 1)]
    ks = [abs(K[i + 1]) for i in range(D + 1)]
    L = [[t] for t in bs]
    H = L

    def step(h, n, upper):
        den = 2 * (n + 2) * n * n
        pack = [[(n + i) ** 2 * u for u in row] for i, row in enumerate(h)]
        ans = []
        for d in range(D + 1):
            width = min(n, D - d) + 1
            v = [(den - 1 if upper else 0)] * width
            if width > 1:
                for k, w in enumerate(h[d + 1]):
                    v[k + 1] += (d + 1) * w
            for i in range(0, d + 1):
                c = ks[d - i] * 2 * (n + d + 2)
                for k in range(min(n, width)):
                    v[k] += c * pack[i][k]
            ans.append([w // den for w in v])
        return ans

    for n in range(1, limit + 1):
        L = step(L, n, False)
        H = step(H, n, True)
        yield n, L[0], H[0]


def left(a):
    """Ascending coefficients of f(1+x)."""
    t = list(a)
    d = len(t) - 1
    for k in range(d):
        for i in range(d - 1, k - 1, -1):
            t[i] += t[i + 1]
    return t


def leaves(lo, hi, j):
    signs = [1 if x > 0 else -1 if y < 0 else 0 for x, y in zip(lo, hi)]
    if not all(signs):
        raise ValueError((len(lo), j, signs))
    v = sum(x != y for x, y in zip(signs, signs[1:]))
    if v < 2 or j == 0:
        return v
    a = leaves(left(lo), left(hi), j - 1)
    b = leaves(left(lo[::-1])[::-1], left(hi[::-1])[::-1], j - 1)
    return a + b


def countjet(n, lo, hi, levels=4):
    d = len(lo) - 1
    z = [(-1) ** i * comb(n - i, d - i) for i in range(d + 1)]
    low = [x * (a if x > 0 else b) for x, a, b in zip(z, lo, hi)]
    h = [x * (b if x > 0 else a) for x, a, b in zip(z, lo, hi)]
    return d - leaves(low, h, levels)


def finite():
    direct = sp.direct(29)[0]
    totals = {}
    for n, lo, hi in prefix(4900, 44):
        if n + 1 <= 29:
            a = direct[n + 1]
            for k, (p, q) in enumerate(zip(lo, hi)):
                assert p * a[0] <= (abs(a[k]) << 192) <= q * a[0]
        if n >= 4:
            v = countjet(n, lo, hi, 5)
            assert v >= 0 and 4 * v * v >= n
            totals[v] = totals.get(v, 0) + 1
    assert sum(totals.values()) == 4897
    print("Descartes bound, frequencies", sorted(totals.items()))
    print("All orders 5..4901 OK")


def zeta(k):
    from itertools import product

    # Anchored, directed walks. The smallest height is zero. Translate by j>=1.
    a, b = sp.bands(k)
    c = [Q(0)] * (2 * k + 1)
    for v in product(range(k), repeat=k):
        if min(v) != 0:
            continue
        base = one = 1
        for s, t in zip(v, v[1:] + v[:1]):
            if s > t + 1:
                break
            base *= a[1 + t - s]
            one *= (b if s == 0 else a)[1 + t - s]
        else:
            h = [2 * v.count(i) + v.count(i - 1) for i in range(max(v) + 2)]
            adj = Q(one - base, 2**k)
            for i, r in enumerate(h):
                adj /= (i + 1) ** r
            c[0] += adj
            for i, r in enumerate(h):
                u = [Q(base, 2**k)]
                for index, d in enumerate(h):
                    if index != i:
                        u = sp.conv(
                            u,
                            [
                                Q(
                                    (-1) ** j * comb(d + j - 1, j),
                                    (index - i) ** (d + j),
                                )
                                for j in range(r)
                            ],
                        )[:r]
                for j, z in enumerate(u):
                    c[r - j] += z
                    c[0] -= z * sum(Q(1, index ** (r - j)) for index in range(1, i + 1))
    assert c[1] == 0
    return c


def forbidden_square():
    out = [Q(11, 2)] + [Q(0)] * 8
    for k in range(1, 5):
        coeff = zeta(k)
        print("xi", k, *coeff)
        for j, c in enumerate(coeff):
            out[j] += (-1) ** k * comb(4, k) * c
    print("Fourth power", *out)
    N = 128
    trace = sp.powers(N, 0, 4)
    value = Q(11, 2) + sum((-1) ** k * comb(4, k) * trace[k] for k in range(1, 5))
    err = sum(comb(4, k) * sp.tail(N, k) for k in range(1, 5))
    print("Truncated walks and error", sp.dec(value, 9), sp.dec(err, 9))
    assert Q(-37, 1000) < value - err < value + err < Q(-35, 1000)
    # Recompute using a finite determinant and exact, absolutely convergent tails.
    for k in range(1, 5):
        coeff = zeta(k)
        h = (
            sum(
                coeff[j] * sum(Q(1, i**j) for i in range(1, 257))
                for j in range(2, len(coeff))
            )
            + coeff[0]
        )
        uncertainty = sum(
            abs(coeff[j]) * Q(1, (j - 1) * 256 ** (j - 1)) for j in range(2, len(coeff))
        )
        assert abs(h - trace[k]) < uncertainty + sp.tail(N, k)
    print("Angular quadratic test < -0.035 OK")


def strip():
    # Taylor majorants for the strip boundary and bounds at r=4.9
    n = 4900
    b = Q(17, 10)
    t = b * b / 2
    assert sum(t**j / factorial(j) for j in range(14)) + 2 * t**14 / factorial(14) < Q(
        17, 4
    )
    A = Q(1001, 1000)
    assert 1 / (1 - t / n) < A
    G = Q(1447, 1000)
    assert t / (1 - t / (3 * n)) ** 2 < G
    r = Q(49, 10)
    assert (n + 1) * r / (n - r) < 5
    assert 4 * Q(7, 10) < Q(168, 100) ** 2 * (1 - Q(7, 10) / n) ** 2
    assert 10 * Q(n, n + 1) > Q(315, 100) ** 2
    d0 = r + Q(2, 3)
    assert 1 - 4 * G / (3 * d0**2) > Q(968, 1000) ** 2
    assert (1 - G / d0) / A > Q(738, 1000)
    assert 1 - Q(3, 16) * Q(262, 1000) ** 2 > Q(993, 1000) ** 2
    assert 3 * (1 + A) / 4 < Q(1501, 1000)
    assert 3 * A * A * r / (8 * d0 * d0) < Q(6, 100)
    assert Q(993, 1000) - Q(1501, 1000) * Q(32, 1000) - Q(6, 100) > Q(884, 1000)
    u, v = Q(1902, 10000), Q(142, 10000)
    assert u * u * d0**3 > r + Q(4, 3)
    assert v * v * 64 * d0**6 > r * r * (3 * r + 1)
    assert Q(17, 4) * (u + v) < Q(871, 1000)
    print(
        "Absolute error <0.871, main term >0.884, first rate <1.68, gap through 1.70 OK"
    )


if __name__ == "__main__":
    bounds()
    constants()
    crosscheck()
    fourier()
    strip()
    forbidden_square()
    exterior()
    finite()
